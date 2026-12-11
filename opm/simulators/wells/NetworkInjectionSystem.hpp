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
#ifndef OPM_NETWORK_INJECTION_SYSTEM_HEADER_INCLUDED
#define OPM_NETWORK_INJECTION_SYSTEM_HEADER_INCLUDED

#include <opm/input/eclipse/EclipseState/Phase.hpp>
#include <opm/input/eclipse/Schedule/VFPInjTable.hpp>
#include <opm/input/eclipse/Schedule/Well/WVFPDP.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/wells/NetworkSolve.hpp>
#include <opm/simulators/wells/VFPHelpers.hpp>
#include <opm/simulators/wells/VFPInjProperties.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Opm::NetworkSolve {

/// The injection network of one phase, solved in its node pressures alone.
///
/// Given the node pressures, everything else follows without iteration: what
/// each well can take at its node's pressure (its tubing curve met with its
/// inflow line, its bhp limit, its rate limit), and how a group's target is
/// shared between its wells. So the wells and the groups are eliminated inside
/// the residual, and there is no active set to switch between iterations: which
/// limit holds a well is the smallest of what each of them allows.
///
/// The eliminated problem is monotone. A well takes more the higher its node's
/// pressure, a branch delivers a lower pressure the more it carries, and a group
/// target only caps the rates. With tubing and branch tables whose bhp falls with
/// rate and rises with thp there is one solution, whether or not the network can
/// carry the group's target. The residual has kinks (table knots, a limit taking
/// over from another), so it is to be solved with a line search: full Newton
/// steps cycle when the target is more than the network can carry.
///
/// Rates are positive surface rates of the injected phase.
template<class Scalar>
class InjectionSystem : public SystemBase<Scalar>
{
public:
    using State = std::vector<Scalar>;
    using ScalarType = Scalar;

    /// What holds a well at its rate.
    enum class Control { Thp, Bhp, Rate, Grup, Fixed };

    struct InjectionNode
    {
        std::string name;
        int parent = -1;                  // -1: the top of a tree
        int vfp_table = NoTable;          // of the branch from the parent
        Scalar efficiency = 1;            // NEFAC
        std::optional<Scalar> fixed_pressure{};  // required at the top of a tree
    };

    /// A group whose own control (RATE, VREP, ...) sets a target for its wells.
    /// Groups further down with a control of their own are separate groups: they
    /// count in this group's total, but take no share of its target.
    struct Group
    {
        std::string name;
        int parent = -1;                  // the nearest group above with a target
        Scalar efficiency = 1;            // of this group in its parent's total
        Scalar target = 0;
    };

    struct Well
    {
        std::string name;
        int node = -1;                    // -1: not on this network
        int group = -1;                   // whose target its rate counts against
        bool takes_share = false;         // and may be held by it (GRUP)
        Scalar guide_rate = 0;            // its rate is guide_rate * lambda on GRUP
        Scalar group_efficiency = 1;      // of its rate in the group's total
        Scalar network_efficiency = 1;    // of its rate in the node's flow

        /// Takes this rate whatever the network does.
        std::optional<Scalar> fixed_rate{};

        /// Inflow in the well state's convention: q = ipr_b * bhp - ipr_a.
        Scalar ipr_a = 0;
        Scalar ipr_b = 0;
        std::optional<Scalar> bhp_limit{};
        std::optional<Scalar> rate_limit{};

        /// Tubing. The well's bhp is the table's value plus WVFPDP's adjustment
        /// minus the hydrostatic correction from the table's datum.
        int vfp_table = NoTable;
        Scalar vfp_dp = 0;
        WVFPDP wvfpdp{};
        /// Unset: the thp is the pressure of the well's node.
        std::optional<Scalar> fixed_thp{};
    };

    /// The most a well takes at a node pressure, and what limits it there.
    struct Capacity
    {
        Scalar rate = 0;
        Scalar slope = 0;                 // d(rate)/d(node pressure)
        Control control = Control::Fixed;
    };

    /// Every well's rate, and what holds it.
    struct Allocation
    {
        std::vector<Scalar> rate;
        std::vector<Control> control;
        /// What the group gives a well that takes part in it: its rate if the
        /// group holds it, else at least its rate.
        std::vector<Scalar> offer;
        /// The guide rate of a well the group holds, zero for the others.
        std::vector<Scalar> weight;
        /// Per group: what it injects.
        std::vector<Scalar> group_rate;
    };

    InjectionSystem(const VFPInjProperties<Scalar>& props, const Phase phase)
        : props_(&props), phase_(phase)
    {}

    /// Nodes are added parent before child.
    int addNode(InjectionNode node)
    {
        nodes_.push_back(std::move(node));
        return static_cast<int>(nodes_.size()) - 1;
    }

    int addGroup(Group group)
    {
        groups_.push_back(std::move(group));
        return static_cast<int>(groups_.size()) - 1;
    }

    int addWell(Well well)
    {
        wells_.push_back(std::move(well));
        return static_cast<int>(wells_.size()) - 1;
    }

    /// Resolve the trees. Call once everything is added.
    void finalize()
    {
        children_.assign(nodes_.size(), {});
        wells_at_.assign(nodes_.size(), {});
        for (std::size_t n = 0; n < nodes_.size(); ++n) {
            if (nodes_[n].parent >= 0) {
                children_[nodes_[n].parent].push_back(static_cast<int>(n));
            }
        }
        members_.assign(groups_.size(), {});
        child_groups_.assign(groups_.size(), {});
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            if (wells_[w].node >= 0) {
                wells_at_[wells_[w].node].push_back(static_cast<int>(w));
            }
            if (wells_[w].group >= 0) {
                members_[wells_[w].group].push_back(static_cast<int>(w));
            }
        }
        for (std::size_t g = 0; g < groups_.size(); ++g) {
            if (groups_[g].parent >= 0) {
                child_groups_[groups_[g].parent].push_back(static_cast<int>(g));
            }
        }
        // Children before parents: deepest first.
        const auto depth = [this](int g) {
            int d = 0;
            while (groups_[g].parent >= 0) {
                g = groups_[g].parent;
                ++d;
            }
            return d;
        };
        group_order_.resize(groups_.size());
        std::iota(group_order_.begin(), group_order_.end(), 0);
        std::stable_sort(group_order_.begin(), group_order_.end(),
                         [&depth](const int a, const int b) { return depth(a) > depth(b); });

        allocation_ = {};
    }

    const std::vector<InjectionNode>& nodes() const { return nodes_; }
    const std::vector<Group>& groups() const { return groups_; }
    const std::vector<Well>& wells() const { return wells_; }

    int size() const override { return static_cast<int>(nodes_.size()); }
    int numWells() const override { return static_cast<int>(wells_.size()); }
    Scalar columnScale(const int) const override { return pressure_scale; }

    State start(const State& node_pressure) const override
    {
        auto x = node_pressure;
        for (std::size_t n = 0; n < nodes_.size(); ++n) {
            if (nodes_[n].fixed_pressure.has_value()) {
                x[n] = *nodes_[n].fixed_pressure;
            }
        }
        return x;
    }

    /// Node pressures with no flow anywhere: a start that assumes nothing.
    State staticPressures() const
    {
        State x(nodes_.size(), Scalar{0});
        for (std::size_t n = 0; n < nodes_.size(); ++n) {
            const auto& node = nodes_[n];
            x[n] = node.fixed_pressure.has_value()
                ? *node.fixed_pressure
                : branch(node, x[node.parent], Scalar{0}).value;
        }
        return x;
    }

    State residual(const State& x) const override
    {
        const auto flow = nodeFlows(allocate(x).rate);
        State r(nodes_.size());
        for (std::size_t n = 0; n < nodes_.size(); ++n) {
            const auto& node = nodes_[n];
            const Scalar p = node.fixed_pressure.has_value()
                ? *node.fixed_pressure
                : branch(node, x[node.parent], flow[n]).value;
            r[n] = (x[n] - p) / pressure_scale;
        }
        return r;
    }

    bool usesAnalyticJacobian() const override { return true; }

    DenseMatrix<Scalar> jacobian(const State& x) const override
    {
        const int size_n = size();
        DenseMatrix<Scalar> J(size_n);

        const auto caps = capacities(x);
        const auto allocation = allocate(caps);
        const auto flow = nodeFlows(allocation.rate);

        std::vector<Lookup> lookups(size_n);
        for (int n = 0; n < size_n; ++n) {
            const auto& node = nodes_[n];
            J(n, n) = Scalar{1} / pressure_scale;
            if (!node.fixed_pressure.has_value()) {
                lookups[n] = branch(node, x[node.parent], flow[n]);
                J(n, node.parent) -= lookups[n].dthp / pressure_scale;
            }
        }
        // How the flows respond to the pressure of each node with wells.
        for (int j = 0; j < size_n; ++j) {
            if (wells_at_[j].empty()) {
                continue;
            }
            std::vector<Scalar> dcap(wells_.size(), Scalar{0});
            for (const int w : wells_at_[j]) {
                dcap[w] = caps[w].slope;
            }
            const auto dflow = nodeFlows(allocationTangent(allocation, dcap));
            for (int n = 0; n < size_n; ++n) {
                if (!nodes_[n].fixed_pressure.has_value()) {
                    J(n, j) -= lookups[n].dflo * dflow[n] / pressure_scale;
                }
            }
        }
        return J;
    }

    /// There is no active set to pick: it follows from the iterate. Only
    /// remembered here for controlLetter().
    bool updateControls(const State& x) override
    {
        allocation_ = allocate(x);
        return false;
    }

    char controlLetter(const int w) const override
    {
        switch (allocation_.control[w]) {
        case Control::Thp:   return 'T';
        case Control::Bhp:   return 'B';
        case Control::Rate:  return 'R';
        case Control::Grup:  return 'G';
        case Control::Fixed: return 'F';
        }
        return '?';
    }

    /// The lookups stay on their tables whatever the step.
    State limitStep(const State&, const State& dx) const override { return dx; }

    State pressures(const State& x) const override { return x; }
    State wellRates(const State& x) const override { return allocate(x).rate; }

    std::vector<std::array<Scalar, 3>> wellPhaseRates(const State& x) const override
    {
        const auto rate = allocate(x).rate;
        std::vector<std::array<Scalar, 3>> out(wells_.size());     // oil, water, gas
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            out[w][phase_ == Phase::GAS ? 2 : (phase_ == Phase::WATER ? 1 : 0)] = rate[w];
        }
        return out;
    }

    State wellBhps(const State& x) const override
    {
        const auto rate = allocate(x).rate;
        State out(wells_.size(), Scalar{0});
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            if (wells_[w].ipr_b > Scalar{0}) {
                out[w] = (rate[w] + wells_[w].ipr_a) / wells_[w].ipr_b;
            }
        }
        return out;
    }

    /// The most well \p w takes at the node pressures \p x.
    Capacity capacity(const int w, const State& x) const
    {
        const auto& well = wells_[w];
        if (well.fixed_rate.has_value()) {
            return {*well.fixed_rate, Scalar{0}, Control::Fixed};
        }
        Capacity cap{std::numeric_limits<Scalar>::max(), Scalar{0}, Control::Fixed};
        const auto consider = [&cap](const Scalar rate, const Scalar slope, const Control control) {
            if (rate < cap.rate) {
                cap = {rate, slope, control};
            }
        };
        if (well.rate_limit.has_value()) {
            consider(*well.rate_limit, Scalar{0}, Control::Rate);
        }
        if (well.bhp_limit.has_value()) {
            consider(std::max(well.ipr_b * *well.bhp_limit - well.ipr_a, Scalar{0}),
                     Scalar{0}, Control::Bhp);
        }
        if (well.vfp_table != NoTable) {
            if (well.fixed_thp.has_value()) {
                consider(thpCapacity(well, *well.fixed_thp).first, Scalar{0}, Control::Thp);
            } else if (well.node >= 0) {
                const auto thp = thpCapacity(well, x[well.node]);
                consider(thp.first, thp.second, Control::Thp);
            }
        }
        return cap;
    }

    std::vector<Capacity> capacities(const State& x) const
    {
        std::vector<Capacity> caps(wells_.size());
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            caps[w] = capacity(static_cast<int>(w), x);
        }
        return caps;
    }

    Allocation allocate(const State& x) const { return allocate(capacities(x)); }

    /// Share the groups' targets between their wells: each group holds its wells
    /// at guide rate times lambda, except those that take less than that by
    /// themselves, and lambda is what makes the group meet its target. Where its
    /// wells cannot take the target between them, the group holds none of them.
    /// Wells without a guide rate get nothing as long as the others take the
    /// target, and share what they leave equally (as in FractionCalculator).
    Allocation allocate(const std::vector<Capacity>& caps) const
    {
        Allocation out;
        out.rate.resize(wells_.size());
        out.control.resize(wells_.size());
        out.offer.assign(wells_.size(), Scalar{0});
        out.weight.assign(wells_.size(), Scalar{0});
        out.group_rate.assign(groups_.size(), Scalar{0});
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            out.rate[w] = caps[w].rate;
            out.control[w] = caps[w].control;
        }
        for (const int g : group_order_) {
            Scalar remaining = groups_[g].target;
            for (const int c : child_groups_[g]) {
                remaining -= groups_[c].efficiency * out.group_rate[c];
            }
            std::vector<int> guided, unguided;
            for (const int w : members_[g]) {
                if (!wells_[w].takes_share) {
                    remaining -= wells_[w].group_efficiency * caps[w].rate;
                } else if (wells_[w].guide_rate > Scalar{0}) {
                    guided.push_back(w);
                } else {
                    unguided.push_back(w);
                }
            }
            remaining = std::max(remaining, Scalar{0});
            const bool held = this->share(guided, caps, remaining, out);
            if (held) {
                // All of the target is taken by the wells with a guide rate.
                for (const int w : unguided) {
                    hold(w, Scalar{0}, Scalar{0}, out);
                }
            } else {
                // What they leave is on offer to each of them as well.
                for (const int w : guided) {
                    out.offer[w] = out.rate[w] + remaining / wells_[w].group_efficiency;
                }
                this->share(unguided, caps, remaining, out);
            }
            for (const int w : members_[g]) {
                out.group_rate[g] += wells_[w].group_efficiency * out.rate[w];
            }
            for (const int c : child_groups_[g]) {
                out.group_rate[g] += groups_[c].efficiency * out.group_rate[c];
            }
        }
        return out;
    }

    /// How the rates respond to the wells' own capacities, at an allocation.
    std::vector<Scalar> allocationTangent(const Allocation& allocation,
                                          const std::vector<Scalar>& dcap) const
    {
        std::vector<Scalar> dq(wells_.size());
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            dq[w] = (allocation.control[w] == Control::Grup) ? Scalar{0} : dcap[w];
        }
        std::vector<Scalar> dgroup(groups_.size(), Scalar{0});
        for (const int g : group_order_) {
            Scalar dremaining = 0;
            Scalar weights = 0;
            for (const int c : child_groups_[g]) {
                dremaining -= groups_[c].efficiency * dgroup[c];
            }
            for (const int w : members_[g]) {
                dremaining -= wells_[w].group_efficiency * dq[w];
                weights += wells_[w].group_efficiency * allocation.weight[w];
            }
            for (const int w : members_[g]) {
                if (allocation.weight[w] > Scalar{0}) {
                    dq[w] = allocation.weight[w] * dremaining / weights;
                }
                dgroup[g] += wells_[w].group_efficiency * dq[w];
            }
            for (const int c : child_groups_[g]) {
                dgroup[g] += groups_[c].efficiency * dgroup[c];
            }
        }
        return dq;
    }

    /// The flow out of every node towards its wells and its children.
    State nodeFlows(const std::vector<Scalar>& well_rate) const
    {
        State flow(nodes_.size(), Scalar{0});
        for (int n = size() - 1; n >= 0; --n) {
            for (const int w : wells_at_[n]) {
                flow[n] += wells_[w].network_efficiency * well_rate[w];
            }
            for (const int c : children_[n]) {
                flow[n] += nodes_[c].efficiency * flow[c];
            }
        }
        return flow;
    }

    /// The wellhead pressure a node's pressure gives a well: a pressure outside
    /// the well's table is taken at the table's end, where the well's own thp
    /// limit is held as well.
    Scalar wellThp(const int table, const Scalar node_pressure) const
    {
        const auto& axis = props_->getTable(table).getTHPAxis();
        return std::clamp(node_pressure,
                          static_cast<Scalar>(axis.front()), static_cast<Scalar>(axis.back()));
    }

    /// Rows are scaled with this.
    static constexpr Scalar pressure_scale = static_cast<Scalar>(unit::barsa);

private:
    /// The guide rate a well shares with: equal shares for those without.
    Scalar sharingGuide(const int w) const
    {
        return wells_[w].guide_rate > Scalar{0} ? wells_[w].guide_rate : Scalar{1};
    }

    /// Put a well on its group. The weight is what its rate follows the group's
    /// with, zero if it doesn't.
    static void hold(const int w, const Scalar rate, const Scalar weight, Allocation& out)
    {
        out.offer[w] = rate;
        out.rate[w] = rate;
        out.control[w] = Control::Grup;
        out.weight[w] = weight;
    }

    /// Share \p remaining between some wells of a group. Returns true if the group
    /// holds some of them, so that all of it is taken, else \p remaining is what is
    /// left. A group with nothing to share holds them all, at zero.
    bool share(std::vector<int>& wells, const std::vector<Capacity>& caps,
               Scalar& remaining, Allocation& out) const
    {
        if (!(remaining > Scalar{0})) {
            for (const int w : wells) {
                hold(w, Scalar{0}, Scalar{0}, out);
            }
            return true;
        }
        Scalar guides = 0;
        for (const int w : wells) {
            guides += wells_[w].group_efficiency * sharingGuide(w);
        }
        // Those that reach their own capacity first, first.
        std::sort(wells.begin(), wells.end(), [this, &caps](const int a, const int b) {
            const Scalar lhs = caps[a].rate / sharingGuide(a);
            const Scalar rhs = caps[b].rate / sharingGuide(b);
            return lhs < rhs || (lhs == rhs && a < b);
        });
        std::size_t first_held = 0;
        for (; first_held < wells.size(); ++first_held) {
            const int w = wells[first_held];
            const Scalar guide = sharingGuide(w);
            if (caps[w].rate / guide > remaining / guides) {
                break;
            }
            remaining -= wells_[w].group_efficiency * caps[w].rate;
            guides -= wells_[w].group_efficiency * guide;
        }
        if (first_held == wells.size()) {
            remaining = std::max(remaining, Scalar{0});
            for (const int w : wells) {
                out.offer[w] = out.rate[w] + remaining / wells_[w].group_efficiency;
            }
            return false;
        }
        const Scalar lambda = std::max(remaining, Scalar{0}) / guides;
        for (std::size_t i = 0; i < wells.size(); ++i) {
            const int w = wells[i];
            const Scalar guide = sharingGuide(w);
            if (i < first_held) {
                out.offer[w] = guide * lambda;
            } else {
                hold(w, guide * lambda, guide, out);
            }
        }
        remaining = 0;
        return true;
    }

private:
    struct Lookup
    {
        Scalar value = 0;
        Scalar dthp = 0;
        Scalar dflo = 0;
    };

    Lookup lookup(const VFPInjTable& table, const Scalar q, const Scalar thp) const
    {
        const auto e = VFPHelpers<Scalar>::bhp(table,
                                               phase_ == Phase::WATER ? q : Scalar{0},
                                               phase_ == Phase::OIL ? q : Scalar{0},
                                               phase_ == Phase::GAS ? q : Scalar{0},
                                               thp);
        return {e.value, e.dthp, e.dflo};
    }

    /// The pressure a branch delivers, kept on the axes of its table like
    /// NetworkPressureComputation does.
    Lookup branch(const InjectionNode& node, const Scalar upstream, const Scalar q) const
    {
        if (node.vfp_table == NoTable) {
            return {upstream, Scalar{1}, Scalar{0}};
        }
        const auto& table = props_->getTable(node.vfp_table);
        const auto& flo = table.getFloAxis();
        const auto& thp = table.getTHPAxis();
        const Scalar q_in = std::clamp(q, static_cast<Scalar>(flo.front()), static_cast<Scalar>(flo.back()));
        const Scalar p_in = std::clamp(upstream, static_cast<Scalar>(thp.front()), static_cast<Scalar>(thp.back()));
        auto out = lookup(table, q_in, p_in);
        if (p_in != upstream) {
            out.dthp = 0;
        }
        if (q_in != q) {
            out.dflo = 0;
        }
        return out;
    }

    /// The well's bhp from its tubing curve.
    Lookup tubing(const Well& well, const VFPInjTable& table, const Scalar q, const Scalar thp) const
    {
        const auto e = lookup(table, q, thp);
        const Scalar scaling = well.wvfpdp.getPLossScalingFactor();
        return {static_cast<Scalar>(e.value + well.wvfpdp.getPressureLoss(e.value, thp) - well.vfp_dp),
                scaling * e.dthp + (Scalar{1} - scaling),
                scaling * e.dflo};
    }

    /// The rate at which the tubing curve meets the inflow line at a node
    /// pressure, and its derivative. At a fixed thp the tubing curve is linear
    /// between the table's flow values, so no iteration is needed. A curve that
    /// crosses more than once gives the crossing with the highest rate.
    std::pair<Scalar, Scalar> thpCapacity(const Well& well, const Scalar node_pressure) const
    {
        if (!(well.ipr_b > Scalar{0})) {
            return {Scalar{0}, Scalar{0}};
        }
        const auto& table = props_->getTable(well.vfp_table);
        const Scalar thp = this->wellThp(well.vfp_table, node_pressure);
        const bool on_axis = (thp == node_pressure);
        const auto& flo = table.getFloAxis();

        // What the inflow needs beyond what the tubing delivers: negative where
        // the well takes more than q.
        const auto shortfall = [&](const Scalar q) {
            return (q + well.ipr_a) / well.ipr_b - tubing(well, table, q, thp).value;
        };
        // d(rate)/d(node pressure) at a crossing inside the interval [lo, hi].
        const auto slope = [&](const Scalar q_mid, const Scalar q) {
            if (!on_axis) {
                return Scalar{0};
            }
            const Scalar dflo = tubing(well, table, q_mid, thp).dflo;
            const Scalar dthp = tubing(well, table, q, thp).dthp;
            return std::max(dthp / (Scalar{1} / well.ipr_b - dflo), Scalar{0});
        };

        Scalar hi = flo.back();
        Scalar f_hi = shortfall(hi);
        if (f_hi < Scalar{0}) {
            // Past the end of the table, on its last slope (as in the well's own solve).
            const Scalar q_mid = Scalar{2} * hi;
            const Scalar dfdq = (shortfall(q_mid) - f_hi) / hi;
            if (!(dfdq > Scalar{0})) {
                return {hi, Scalar{0}};
            }
            const Scalar q = hi - f_hi / dfdq;
            return {q, slope(q_mid, q)};
        }
        for (int i = static_cast<int>(flo.size()) - 2; i >= -1; --i) {
            const Scalar lo = (i >= 0) ? static_cast<Scalar>(flo[i]) : Scalar{0};
            if (!(lo < hi)) {
                continue;
            }
            const Scalar f_lo = shortfall(lo);
            if (f_lo < Scalar{0}) {
                const Scalar q = lo + (hi - lo) * (-f_lo) / (f_hi - f_lo);
                return {q, slope(Scalar{0.5} * (lo + hi), q)};
            }
            hi = lo;
            f_hi = f_lo;
        }
        return {Scalar{0}, Scalar{0}};     // cannot inject at this pressure
    }

    const VFPInjProperties<Scalar>* props_;
    Phase phase_;
    std::vector<InjectionNode> nodes_;
    std::vector<Group> groups_;
    std::vector<Well> wells_;
    std::vector<std::vector<int>> children_;
    std::vector<std::vector<int>> wells_at_;
    std::vector<std::vector<int>> members_;
    std::vector<std::vector<int>> child_groups_;
    std::vector<int> group_order_;
    Allocation allocation_;
};

/// Solve an injection network from \p node_pressure, then, if that fails, from
/// the pressures without flow.
template<class Scalar>
Result<Scalar> solveInjection(InjectionSystem<Scalar>& system,
                              const std::vector<Scalar>& node_pressure,
                              const Parameters<Scalar>& params)
{
    auto result = solve(system, node_pressure, params, LineSearch{});
    if (!result.converged) {
        auto second = solve(system, system.staticPressures(), params, LineSearch{});
        if (second.converged || second.best_residual < result.best_residual) {
            result = std::move(second);
        }
    }
    return result;
}

} // namespace Opm::NetworkSolve

#endif // OPM_NETWORK_INJECTION_SYSTEM_HEADER_INCLUDED
