/*
  Copyright 2021 Equinor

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

#ifndef OPM_GROUPSTATE_HEADER_INCLUDED
#define OPM_GROUPSTATE_HEADER_INCLUDED

#include <opm/input/eclipse/EclipseState/Phase.hpp>

#include <opm/input/eclipse/Schedule/Group/GPMaint.hpp>
#include <opm/input/eclipse/Schedule/Group/Group.hpp>

#include <opm/simulators/wells/WellContainer.hpp>

#include <algorithm>
#include <map>
#include <optional>
#include <vector>
#include <utility>

namespace Opm {

    class GConSump;
    class Schedule;
    class SummaryState;

template<class Scalar>
class GroupState {
public:
    GroupState() = default;
    explicit GroupState(std::size_t num_phases);

    static GroupState serializationTestObject();

    bool operator==(const GroupState& other) const;

    bool has_production_rates(const std::string& gname) const;
    void update_production_rates(const std::string& gname,
                                 const std::vector<Scalar>& rates);
    void update_network_leaf_node_injection_rates(const std::string& gname,
                                 const std::vector<Scalar>& rates);
    void update_network_leaf_node_production_rates(const std::string& gname,
                                 const std::vector<Scalar>& rates);
    const std::vector<Scalar>& production_rates(const std::string& gname) const;
    bool has_network_leaf_node_injection_rates(const std::string& gname) const;
    const std::vector<Scalar>& network_leaf_node_injection_rates(const std::string& gname) const;
    bool has_network_leaf_node_production_rates(const std::string& gname) const;
    const std::vector<Scalar>& network_leaf_node_production_rates(const std::string& gname) const;

    void update_well_group_thp(const std::string& gname, const double& thp);
    Scalar well_group_thp(const std::string& gname) const;
    bool is_autochoke_group(const std::string& gname) const;

    bool has_production_reduction_rates(const std::string& gname) const;
    void update_production_reduction_rates(const std::string& gname,
                                           const std::vector<Scalar>& rates);
    const std::vector<Scalar>& production_reduction_rates(const std::string& gname) const;

    void update_prev_production_rates(const std::string& gname, const std::vector<Scalar>& rates);
    const std::vector<Scalar>& prev_production_rates(const std::string& gname) const;

    bool has_injection_reduction_rates(const std::string& gname) const;
    void update_injection_reduction_rates(const std::string& gname,
                                          const std::vector<Scalar>& rates);
    const std::vector<Scalar>& injection_reduction_rates(const std::string& gname) const;

    bool has_injection_reservoir_rates(const std::string& gname) const;
    void update_injection_reservoir_rates(const std::string& gname,
                                          const std::vector<Scalar>& rates);
    const std::vector<Scalar>& injection_reservoir_rates(const std::string& gname) const;

    bool has_injection_surface_rates(const std::string& gname) const;
    void update_injection_surface_rates(const std::string& gname,
                                        const std::vector<Scalar>& rates);
    const std::vector<Scalar>& injection_surface_rates(const std::string& gname) const;

    void update_injection_rein_rates(const std::string& gname,
                                     const std::vector<Scalar>& rates);
    const std::vector<Scalar>& injection_rein_rates(const std::string& gname) const;

    void update_injection_vrep_rate(const std::string& gname, Scalar rate);
    Scalar injection_vrep_rate(const std::string& gname) const;

    void update_grat_sales_target(const std::string& gname, Scalar target);
    Scalar grat_sales_target(const std::string& gname) const;
    bool has_grat_sales_target(const std::string& gname) const;

    void update_gpmaint_target(const std::string& gname, Scalar target);
    Scalar gpmaint_target(const std::string& gname) const;
    bool has_gpmaint_target(const std::string& gname) const;

    bool has_field_or_none_control(const std::string& gname) const;
    bool has_field_or_none_control(const std::string& gname, Phase injection_phase) const;
    bool has_production_control(const std::string& gname) const;
    void production_control(const std::string& gname, Group::ProductionCMode cmode);
    Group::ProductionCMode production_control(const std::string& gname) const;
    const std::map<std::string, Group::ProductionCMode>& get_production_controls() const;

    /// @brief Forget the rate limits of the last time step.
    void reset_rate_controls();

    /// @brief Set the control that the master model of a coupled run gives a group.
    /// @details Forgets the rate limits of the group in this time step, because the
    ///   group has not returned to this control by itself.
    void set_master_production_control(const std::string& gname, Group::ProductionCMode cmode);

    /// @brief Note the rate limit that controls each production group.
    /// @details Rate limits are ORAT, WRAT, GRAT and LRAT.  Called for the
    ///   first time in a time step, this notes the controls of the last
    ///   accepted time step.
    void update_rate_controls();

    /// @brief The rate limit by which a production group keeps dividing its
    ///   target for the rest of the time step.
    /// @return The first rate limit of the group in this time step if the group
    ///   has returned to a rate limit that it had left, otherwise nothing.
    std::optional<Group::ProductionCMode>
    kept_rate_control(const std::string& gname) const;

    bool has_injection_control(const std::string& gname, Phase phase) const;
    void injection_control(const std::string& gname, Phase phase, Group::InjectionCMode cmode);
    Group::InjectionCMode injection_control(const std::string& gname, Phase phase) const;

    void update_number_of_wells_under_group_control(const std::string& gname, int number);
    int number_of_wells_under_group_control(const std::string& gname) const;

    void update_number_of_wells_under_inj_group_control(const std::string& gname, Phase phase, int number);
    int number_of_wells_under_inj_group_control(const std::string& gname, Phase phase) const;


    /// @brief Compute the requested gas consumption rate and the gas import
    ///   rate of each group from the GCONSUMP input.
    /// @details The rates of the child groups are included, each times the
    ///   child's efficiency factor.  The consumption is not limited to the gas
    ///   the group has, see gconsump_limited_rate() for that.  No well rates
    ///   are needed, so it is enough to call this at the start of a time step.
    ///   It must be called before the consumption is limited, since the import
    ///   rate is part of the gas a group has.
    void update_gconsump(const Schedule& schedule, const int report_step, const SummaryState& summary_state);

    /// @brief The requested gas consumption rate (first) and the gas import
    ///   rate (second) of a group, from update_gconsump().
    const std::pair<Scalar, Scalar>& gconsump_rates(const std::string& gname) const;

    /// @brief Limit the gas consumption of each group to the gas it has, and
    ///   take the limited consumption out of the group's reinjection rate.
    /// @details The gas a group has is its gas production plus import,
    ///   that is, the gas phase of its reinjection rate before the
    ///   consumption is taken out.  Child groups are limited first, and the
    ///   consumption of a group is its own GCONSUMP rate plus the limited
    ///   consumption of its child groups, each times the child's efficiency
    ///   factor, limited to the gas of the group.  Call this after the
    ///   reinjection rates have been summed over the ranks, and only once
    ///   for each time they are recomputed: a second call would take the
    ///   consumption out again.  Without any GCONSUMP record nothing is
    ///   computed, and gconsump_limited_rate() returns nullopt.
    /// @param schedule The schedule, for the group tree and GCONSUMP.
    /// @param report_step The current report step.
    /// @param summary_state For UDA values in GCONSUMP.
    /// @param gas_pos Active phase index of the gas phase.
    void take_gconsump_out_of_rein_rates(const Schedule& schedule,
                                         const int report_step,
                                         const SummaryState& summary_state,
                                         const int gas_pos);

    /// @brief Limit the gas consumption of each group to a given amount of
    ///   gas.  The same rule as above, without changing the reinjection rates.
    /// @details Use this to limit the consumption to other rates than those
    ///   behind the reinjection rates, e.g. the converged rates at the end of
    ///   a time step.
    /// @param schedule The schedule.
    /// @param report_step Report step index
    /// @param summary_state Summary state.
    /// @param available_gas Gas production plus import of each group, summed
    ///   over the ranks.  A group that is not in the map is not limited.
    void update_gconsump_limited(const Schedule& schedule,
                                 const int report_step,
                                 const SummaryState& summary_state,
                                 const std::map<std::string, Scalar>& available_gas);

    /// @brief The limited gas consumption rate of a group and its
    ///   subordinate groups, or nothing if neither
    ///   take_gconsump_out_of_rein_rates() nor update_gconsump_limited() has
    ///   computed one.
    std::optional<Scalar> gconsump_limited_rate(const std::string& gname) const;

    struct GroupPotential {
        Scalar oil_rate;
        Scalar gas_rate;
        Scalar water_rate;

        GroupPotential(Scalar oil = 0.0, Scalar gas = 0.0, Scalar water = 0.0)
            : oil_rate(oil), gas_rate(gas), water_rate(water) {}
    };
    bool has_production_group_potential(const std::string& gname) const;
    void update_group_production_potential(
        const std::string& gname, Scalar oil_rate, Scalar gas_rate, Scalar water_rate
    );
    const GroupPotential& get_production_group_potential(const std::string& gname) const;

    std::size_t data_size() const;
    std::size_t collect(Scalar* data) const;
    std::size_t distribute(const Scalar* data);

    GPMaint::State& gpmaint(const std::string& gname);

    template<class Comm>
    void communicate_rates(const Comm& comm)
    {
        // Note that injection_group_vrep_rates is handled separate from
        // the forAllGroupData() function, since it contains single doubles,
        // not vectors.

        // Create a function that calls some function
        // for all the individual data items to simplify
        // the further code.
        auto iterateContainer = [](auto& container, const auto& func) {
            for (auto& x : container) {
                func(x.second);
            }
        };


        auto forAllGroupData = [&](auto& func) {
            iterateContainer(m_production_rates, func);
            iterateContainer(m_network_leaf_node_injection_rates, func);
            iterateContainer(m_network_leaf_node_production_rates, func);
            iterateContainer(prod_red_rates, func);
            iterateContainer(inj_red_rates, func);
            iterateContainer(inj_resv_rates, func);
            iterateContainer(inj_rein_rates, func);
            iterateContainer(inj_surface_rates, func);
        };

        // Compute the size of the data.
        std::size_t sz = 0;
        auto computeSize = [&sz](const auto& v) {
            sz += v.size();
        };
        forAllGroupData(computeSize);
        sz += this->inj_vrep_rate.size();

        // Make a vector and collect all data into it.
        std::vector<Scalar> data(sz);
        std::size_t pos = 0;

        // That the collect function mutates the vector v is an artifact for
        // testing.
        auto doCollect = [&data, &pos](auto& v) {
            for (auto& x : v) {
                data[pos++] = x;
                x = -1;
            }
        };
        forAllGroupData(doCollect);
        for (const auto& x : this->inj_vrep_rate) {
            data[pos++] = x.second;
        }
        if (pos != sz)
            throw std::logic_error("Internal size mismatch when collecting groupData");

        // Communicate it with a single sum() call.
        comm.sum(data.data(), data.size());

        // Distribute the summed vector to the data items.
        pos = 0;
        auto doDistribute = [&data, &pos](auto& v) {
            std::copy_n(data.begin() + pos, v.size(), v.begin());
            pos += v.size();
        };
        forAllGroupData(doDistribute);
        for (auto& x : this->inj_vrep_rate) {
            x.second = data[pos++];
        }
        if (pos != sz)
            throw std::logic_error("Internal size mismatch when distributing groupData");
    }

    /// @brief Sum the production or the injection target reduction rates of
    ///   all groups across the ranks of a communicator.
    /// @details updateGroupTargetReduction() leaves per-rank partial sums
    ///   (a well contributes on the rank that owns it, a reservoir-coupling
    ///   master group only on rank 0).  communicate_rates() sums them together
    ///   with all other group rates; this sums only the one kind of reduction
    ///   rates, for code that recomputes them after communicate_rates() has
    ///   already made the other group rates global.
    /// @param comm The communicator to sum over.
    /// @param is_injector True for the injection reduction rates, false for
    ///   the production ones.
    template<class Comm>
    void communicate_reduction_rates(const Comm& comm, const bool is_injector)
    {
        auto& rates = is_injector ? this->inj_red_rates : this->prod_red_rates;
        std::vector<Scalar> data;
        for (const auto& [gname, v] : rates) {
            data.insert(data.end(), v.begin(), v.end());
        }
        comm.sum(data.data(), data.size());
        std::size_t pos = 0;
        for (auto& [gname, v] : rates) {
            std::copy_n(data.begin() + pos, v.size(), v.begin());
            pos += v.size();
        }
    }

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(num_phases);
        serializer(m_production_rates);
        serializer(m_network_leaf_node_injection_rates);
        serializer(m_network_leaf_node_production_rates);
        serializer(production_controls);
        serializer(m_rate_controls);
        serializer(m_prev_production_rates);
        serializer(group_thp);
        serializer(prod_red_rates);
        serializer(inj_red_rates);
        serializer(inj_surface_rates);
        serializer(inj_resv_rates);
        serializer(inj_rein_rates);
        serializer(inj_vrep_rate);
        serializer(m_grat_sales_target);
        serializer(m_gpmaint_target);
        serializer(injection_controls);
        serializer(gpmaint_state);
        serializer(m_gconsump_rates);
        serializer(m_gconsump_limited_rates);
        serializer(m_number_of_wells_under_group_control);
        serializer(m_number_of_wells_under_inj_group_control);
    }

private:
    std::size_t num_phases{};
    std::map<std::string, std::vector<Scalar>> m_production_rates;
    std::map<std::string, std::vector<Scalar>> m_network_leaf_node_injection_rates;
    std::map<std::string, std::vector<Scalar>> m_network_leaf_node_production_rates;
    std::map<std::string, Group::ProductionCMode> production_controls;
    // The rate limits of each production group in this time step, in their order.
    std::map<std::string, std::vector<Group::ProductionCMode>> m_rate_controls;
    std::map<std::string, std::vector<Scalar>> m_prev_production_rates;
    std::map<std::string, std::vector<Scalar>> prod_red_rates;
    std::map<std::string, std::vector<Scalar>> inj_red_rates;
    std::map<std::string, std::vector<Scalar>> inj_surface_rates;
    std::map<std::string, std::vector<Scalar>> inj_resv_rates;
    std::map<std::string, std::vector<Scalar>> inj_rein_rates;
    std::map<std::string, Scalar> inj_vrep_rate;
    std::map<std::string, Scalar> m_grat_sales_target;
    std::map<std::string, Scalar> m_gpmaint_target;
    std::map<std::string, Scalar> group_thp;
    std::map<std::string, GroupPotential> production_group_potentials;
    std::map<std::string, int> m_number_of_wells_under_group_control;
    std::map<std::pair<Phase, std::string>, int> m_number_of_wells_under_inj_group_control;


    std::map<std::pair<Phase, std::string>, Group::InjectionCMode> injection_controls;
    WellContainer<GPMaint::State> gpmaint_state;
    std::map<std::string, std::pair<Scalar, Scalar>> m_gconsump_rates; // Pair with {consumption_rate, import_rate} for each group
    std::map<std::string, Scalar> m_gconsump_limited_rates; // Consumption rate limited to the gas of each group
    static constexpr std::pair<Scalar, Scalar> zero_pair = {0.0, 0.0};
};

}

#endif
