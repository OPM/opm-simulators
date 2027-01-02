/*
  Copyright 2026 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
#include <config.h>

#include <opm/simulators/utils/ScheduleDistributor.hpp>

#if HAVE_MPI
#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/utility/MemPacker.hpp>
#include <opm/common/utility/Serializer.hpp>

#include <opm/input/eclipse/Schedule/Action/Actions.hpp>
#include <opm/input/eclipse/Schedule/Action/ASTNode.hpp>
#include <opm/input/eclipse/Schedule/GasLiftOpt.hpp>
#include <opm/input/eclipse/Schedule/Group/GConSale.hpp>
#include <opm/input/eclipse/Schedule/Group/GConSump.hpp>
#include <opm/input/eclipse/Schedule/Group/GroupEconProductionLimits.hpp>
#include <opm/input/eclipse/Schedule/Group/GroupSatelliteInjection.hpp>
#include <opm/input/eclipse/Schedule/Group/GSatProd.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRateConfig.hpp>
#include <opm/input/eclipse/Schedule/MSW/SICD.hpp>
#include <opm/input/eclipse/Schedule/MSW/Valve.hpp>
#include <opm/input/eclipse/Schedule/MSW/WellSegments.hpp>
#include <opm/input/eclipse/Schedule/Network/Balance.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/ReservoirCouplingInfo.hpp>
#include <opm/input/eclipse/Schedule/RFTConfig.hpp>
#include <opm/input/eclipse/Schedule/RPTConfig.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ScheduleState.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQASTNode.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQActive.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQConfig.hpp>
#include <opm/input/eclipse/Schedule/Well/NameOrder.hpp>
#include <opm/input/eclipse/Schedule/Well/WDFAC.hpp>
#include <opm/input/eclipse/Schedule/Well/WELDRAW.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellBrineProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/Connection.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>
#include <opm/input/eclipse/Schedule/Well/WellEconProductionLimits.hpp>
#include <opm/input/eclipse/Schedule/Well/WellFoamProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/WellFractureSeeds.hpp>
#include <opm/input/eclipse/Schedule/Well/WellMICPProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/WellPolymerProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestConfig.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTracerProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/WList.hpp>
#include <opm/input/eclipse/Schedule/Well/WListManager.hpp>
#include <opm/input/eclipse/Schedule/Well/WVFPDP.hpp>
#include <opm/input/eclipse/Schedule/Well/WVFPEXP.hpp>

#include <cstdlib>
#include <iostream>
#include <string>
#include <limits>
#include <optional>
#include <stdexcept>

#include <fmt/format.h>
#endif // HAVE_MPI

namespace Opm {

#if HAVE_MPI
namespace {

/// What every rank holds of the schedule before any report step is sent.
struct PartialBase
{
    Schedule& schedule;

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        schedule.serializePartialBase(serializer);
    }
};

/// Report steps in full; the receivers learn which from the message.
struct ReportSteps
{
    Schedule& schedule;
    std::vector<std::size_t>& steps;

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(steps);
        for (const auto step : steps) {
            schedule.serializeReportStep(serializer, step);
        }
    }
};

/// Copies of report steps, to check the ones sent.
struct ReportStepCopies
{
    const Schedule& schedule;
    std::vector<std::size_t>& steps;
    std::vector<ScheduleState>& states;

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(steps);
        if (serializer.isSerializing()) {
            for (const auto step : steps) {
                serializer(schedule[step]);
            }
        }
        else {
            states.resize(steps.size());
            for (auto& state : states) {
                serializer(state);
            }
        }
    }
};

/// The parts of two report steps that differ, for check mode.
std::string differences(const ScheduleState& a, const ScheduleState& b)
{
    std::vector<std::string> parts;
    const auto compare = [&parts](const char* name, const auto& getA, const auto& getB)
    {
        try {
            if (!(getA() == getB())) {
                parts.emplace_back(name);
            }
        }
        catch (const std::exception&) {
            parts.emplace_back(std::string(name) + " (missing)");
        }
    };
#define OPM_COMPARE_PTR(member) \
    compare(#member, [&a]() -> decltype(auto) { return a.member.get(); }, \
                     [&b]() -> decltype(auto) { return b.member.get(); })
#define OPM_COMPARE_FUN(member) \
    compare(#member, [&a]() -> decltype(auto) { return a.member(); }, \
                     [&b]() -> decltype(auto) { return b.member(); })
#define OPM_COMPARE_MAP(member) \
    compare(#member, [&a]() -> decltype(auto) { return (a.member); }, \
                     [&b]() -> decltype(auto) { return (b.member); })
    OPM_COMPARE_FUN(tuning);
    OPM_COMPARE_FUN(events);
    OPM_COMPARE_FUN(wellgroup_events);
    OPM_COMPARE_FUN(wellcompletion_events);
    OPM_COMPARE_FUN(geo_keywords);
    OPM_COMPARE_FUN(message_limits);
    OPM_COMPARE_PTR(gconsale);
    OPM_COMPARE_PTR(gconsump);
    OPM_COMPARE_PTR(gecon);
    OPM_COMPARE_PTR(guide_rate);
    OPM_COMPARE_PTR(wlist_manager);
    OPM_COMPARE_PTR(well_order);
    OPM_COMPARE_PTR(group_order);
    OPM_COMPARE_PTR(actions);
    OPM_COMPARE_PTR(udq);
    OPM_COMPARE_PTR(udq_active);
    OPM_COMPARE_PTR(pavg);
    OPM_COMPARE_PTR(wtest_config);
    OPM_COMPARE_PTR(glo);
    OPM_COMPARE_PTR(network);
    OPM_COMPARE_PTR(network_balance);
    OPM_COMPARE_PTR(rescoup);
    OPM_COMPARE_PTR(rpt_config);
    OPM_COMPARE_PTR(rft_config);
    OPM_COMPARE_PTR(rst_config);
    OPM_COMPARE_PTR(oilvap);
    OPM_COMPARE_PTR(bhp_defaults);
    OPM_COMPARE_PTR(source);
    OPM_COMPARE_PTR(wcycle);
    OPM_COMPARE_PTR(wlist_tracker);
    OPM_COMPARE_MAP(vfpprod);
    OPM_COMPARE_MAP(vfpinj);
    OPM_COMPARE_MAP(groups);
    OPM_COMPARE_MAP(satelliteProduction);
    OPM_COMPARE_MAP(satelliteInjection);
    OPM_COMPARE_MAP(injectionNetwork);
    OPM_COMPARE_MAP(inj_streams);
#undef OPM_COMPARE_PTR
#undef OPM_COMPARE_FUN
#undef OPM_COMPARE_MAP
    for (const auto& [name, well] : a.wells) {
        const auto other = b.wells.get_ptr(name);
        if (!other) {
            parts.push_back("well " + name + " (missing)");
        }
        else if (!(*well == *other)) {
            std::string detail;
            const auto& ca = well->getConnections();
            const auto& cb = other->getConnections();
            if (!(ca == cb)) {
                detail = fmt::format(" (connections: {} vs {}", ca.size(), cb.size());
                for (std::size_t c = 0; c < std::min(ca.size(), cb.size()); ++c) {
                    if (!(ca[c] == cb[c])) {
                        detail += fmt::format("; #{}: {} | {}", c, ca[c].str(), cb[c].str());
                        break;
                    }
                }
                detail += ")";
            }
            parts.push_back("well " + name + detail);
        }
    }
    if (a.wells.size() != b.wells.size()) {
        parts.emplace_back("number of wells");
    }
    std::string result;
    for (const auto& part : parts) {
        result += (result.empty() ? "" : ", ") + part;
    }
    return result;
}

/// Broadcasts from rank 0, packing with memcpy.
class Broadcaster : public Serializer<Serialization::MemPacker>
{
public:
    Broadcaster(Parallel::Communication comm, const bool persistent)
        : Serializer<Serialization::MemPacker>(packer_)
        , comm_(comm)
    {
        this->setPersistentPointers(persistent);
    }

    /// Returns the size of the message.
    template<class T>
    std::size_t broadcast(T& data)
    {
        constexpr int root = 0;
        constexpr auto failed = std::numeric_limits<std::size_t>::max();
        if (comm_.rank() == root) {
            try {
                this->pack(data);
            }
            catch (...) {
                m_packSize = failed;
                comm_.broadcast(&m_packSize, 1, root);
                throw;
            }
            comm_.broadcast(&m_packSize, 1, root);
            this->broadcastChunked(root);
        }
        else {
            comm_.broadcast(&m_packSize, 1, root);
            if (m_packSize == failed) {
                throw std::runtime_error("Rank 0 failed to send the schedule");
            }
            m_buffer.resize(m_packSize);
            this->broadcastChunked(root);
            this->unpack(data);
        }
        return m_packSize;
    }

private:
    void broadcastChunked(const int root)
    {
        constexpr std::size_t maxChunkSize = std::numeric_limits<int>::max();
        std::size_t pos = 0;
        while (m_packSize - pos > maxChunkSize) {
            comm_.broadcast(m_buffer.data() + pos, maxChunkSize, root);
            pos += maxChunkSize;
        }
        comm_.broadcast(m_buffer.data() + pos, static_cast<int>(m_packSize - pos), root);
    }

    const Serialization::MemPacker packer_{};
    Parallel::Communication comm_;
};

} // Anonymous namespace

class ScheduleDistributor::Impl
{
public:
    explicit Impl(Parallel::Communication comm)
        : comm_(comm)
        , messages_(comm, true)
        , check_(std::getenv("OPM_CHECK_SCHEDULE_DISTRIBUTION") != nullptr)
    {}

    void sendBase(Schedule& schedule)
    {
        auto message = PartialBase{schedule};
        const auto bytes = messages_.broadcast(message);
        if (this->unresolved() > 0) {
            throw std::logic_error("Incomplete partial schedule received");
        }
        if (comm_.rank() == 0) {
            OpmLog::info(fmt::format("Schedule held in full on rank 0 only; "
                                     "the other ranks received {:.1f} MB of it",
                                     bytes / 1.0e6));
        }
    }

    void send(Schedule& schedule, std::vector<std::size_t> steps)
    {
        auto message = ReportSteps{schedule, steps};
        messages_.broadcast(message);
        if (this->unresolved() > 0) {
            // A receiver no longer has objects referred to: send everything.
            messages_.clearPersistentPointers();
            messages_.broadcast(message);
            if (this->unresolved() > 0) {
                throw std::logic_error("Report steps of the schedule not received");
            }
        }
        messages_.prunePersistentPointers();

        if (check_) {
            this->check(schedule, steps);
        }
    }

    std::optional<std::size_t> current_step_{};

private:
    std::size_t unresolved() const
    {
        return comm_.sum(comm_.rank() == 0 ? std::size_t{0} : messages_.unresolvedPointers());
    }

    void check(const Schedule& schedule, std::vector<std::size_t> steps) const
    {
        auto states = std::vector<ScheduleState>{};
        auto message = ReportStepCopies{schedule, steps, states};
        Broadcaster(comm_, false).broadcast(message);

        int differ = 0;
        if (comm_.rank() != 0) {
            for (std::size_t i = 0; i < steps.size(); ++i) {
                for (const auto& well : states[i].wells) {
                    if (well.second) {
                        well.second->updateUnitSystem(&schedule.getUnits());
                    }
                }
                // Fill the cache of restart output records on both sides.
                states[i].udq_active().iuad();
                schedule[steps[i]].udq_active().iuad();
                if (!(schedule[steps[i]] == states[i])) {
                    ++differ;
                    std::cerr << fmt::format("Rank {}: report step {} differs from rank 0's: {}\n",
                                             comm_.rank(), steps[i],
                                             differences(schedule[steps[i]], states[i]));
                }
            }
        }
        if (comm_.sum(differ) > 0) {
            throw std::logic_error("Report steps of the schedule differ from rank 0's");
        }
    }

    Parallel::Communication comm_;
    Broadcaster messages_;
    bool check_{false};
};
#else
class ScheduleDistributor::Impl
{};
#endif // HAVE_MPI

ScheduleDistributor& ScheduleDistributor::instance()
{
    static ScheduleDistributor distributor;
    return distributor;
}

ScheduleDistributor::ScheduleDistributor() = default;

ScheduleDistributor::~ScheduleDistributor() = default;

bool ScheduleDistributor::active() const
{
    return impl_ != nullptr;
}

void ScheduleDistributor::deactivate()
{
    impl_.reset();
}

#if HAVE_MPI
void ScheduleDistributor::distribute(Parallel::Communication comm,
                                     Schedule& schedule,
                                     const std::vector<std::size_t>& steps)
{
    impl_.reset();
    if (comm.size() == 1) {
        return;
    }

    impl_ = std::make_unique<Impl>(comm);
    impl_->sendBase(schedule);
    impl_->send(schedule, steps);
}

void ScheduleDistributor::beginReportStep(Schedule& schedule, const std::size_t step)
{
    if (!impl_ || impl_->current_step_ == step) {
        return;
    }

    impl_->current_step_ = step;
    auto steps = std::vector<std::size_t>{step};
    if (step + 1 < schedule.size()) {
        steps.push_back(step + 1);
    }
    impl_->send(schedule, steps);
    if (step > 1) {
        schedule.dropReportSteps(1, step - 1);
    }
}

void ScheduleDistributor::sendReportSteps(Schedule& schedule,
                                          const std::vector<std::size_t>& steps)
{
    if (impl_) {
        impl_->send(schedule, steps);
    }
}

void ScheduleDistributor::sendChangesFrom(Schedule& schedule, const std::size_t step)
{
    if (!impl_) {
        return;
    }

    auto steps = std::vector<std::size_t>{step};
    if (step + 1 < schedule.size()) {
        steps.push_back(step + 1);
    }
    if (step + 2 < schedule.size()) {
        steps.push_back(schedule.size() - 1);
    }
    impl_->send(schedule, steps);
}
#else
void ScheduleDistributor::distribute(Parallel::Communication,
                                     Schedule&,
                                     const std::vector<std::size_t>&)
{}

void ScheduleDistributor::beginReportStep(Schedule&, std::size_t)
{}

void ScheduleDistributor::sendReportSteps(Schedule&, const std::vector<std::size_t>&)
{}

void ScheduleDistributor::sendChangesFrom(Schedule&, std::size_t)
{}
#endif // HAVE_MPI

} // namespace Opm
