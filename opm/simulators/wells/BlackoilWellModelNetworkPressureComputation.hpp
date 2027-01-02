/*
  Copyright 2020-2026 Equinor ASA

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

#ifndef OPM_BLACKOIL_WELL_MODEL_NETWORK_PRESSURE_COMPUTATION_HPP
#define OPM_BLACKOIL_WELL_MODEL_NETWORK_PRESSURE_COMPUTATION_HPP

#include <opm/common/TimingMacros.hpp>

#include <opm/input/eclipse/Schedule/Group/GConSump.hpp>
#include <opm/input/eclipse/Schedule/Group/GSatProd.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ScheduleState.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>
#include <opm/input/eclipse/Schedule/VFPProdTable.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/output/data/Groups.hpp>

#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>
#include <opm/simulators/wells/VFPHelpers.hpp>
#include <opm/simulators/wells/VFPInjProperties.hpp>
#include <opm/simulators/wells/VFPProdProperties.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <map>
#include <ranges>
#include <set>
#include <stack>
#include <string>
#include <utility>
#include <vector>

namespace Opm {

/// Result of a single network branch VFP lookup.
template<typename Scalar>
struct NetworkBranchPressure
{
    Scalar pressure{0.0};
    // False when the table has no solution at this point (zero-filled cells give
    // bhp <= 1 atm); the pressure must then not be used as a node pressure.
    bool valid{true};
    // True when the flow rate or upstream pressure had to be clamped to the table axes.
    bool clamped{false};
};

namespace detail {
    /// Clamp injection-network VFP lookup points to the table axes. Scale
    /// nonzero rates uniformly to preserve their phase fractions.
    template<typename Scalar, typename IndexTraits, typename Table>
    bool clampToTableAxes(const Table& table, std::vector<Scalar>& rates, Scalar& up_press)
    {
        bool clamped = false;
        const auto& thp_axis = table.getTHPAxis();
        const Scalar thp_lo = thp_axis.front();
        const Scalar thp_hi = thp_axis.back();
        if (up_press < thp_lo || up_press > thp_hi) {
            up_press = std::clamp(up_press, thp_lo, thp_hi);
            clamped = true;
        }
        const auto& flo_axis = table.getFloAxis();
        const Scalar flo = std::abs(getFlo(table,
                                           rates[IndexTraits::waterPhaseIdx],
                                           rates[IndexTraits::oilPhaseIdx],
                                           rates[IndexTraits::gasPhaseIdx]));
        const Scalar flo_hi = flo_axis.back();
        if (flo > flo_hi && flo > 0.0) {
            const Scalar s = flo_hi / flo;
            std::ranges::transform(rates, rates.begin(), [s](const auto r) { return s * r; });
            clamped = true;
        } else if (flo < flo_axis.front()) {
            const Scalar flo_lo = flo_axis.front();
            if (flo > 0.0) {
                const Scalar s = flo_lo / flo;
                std::ranges::transform(rates, rates.begin(), [s](const auto r) { return s * r; });
            } else {
                // A zero vector cannot be scaled. Choose the phase represented
                // by the VFPINJ flow axis for this lookup only.
                switch (table.getFloType()) {
                case VFPInjTable::FLO_TYPE::FLO_OIL:
                    rates[IndexTraits::oilPhaseIdx] = flo_lo;
                    break;
                case VFPInjTable::FLO_TYPE::FLO_WAT:
                    rates[IndexTraits::waterPhaseIdx] = flo_lo;
                    break;
                case VFPInjTable::FLO_TYPE::FLO_GAS:
                    rates[IndexTraits::gasPhaseIdx] = flo_lo;
                    break;
                }
            }
            clamped = true;
        }
        return clamped;
    }
} // namespace detail

namespace detail {
    /// Whether or not a node takes part in the extended network, i.e., is
    /// attached to at least one branch.
    inline bool isConnectedNetworkNode(const Network::ExtNetwork& network,
                                       const std::string& name)
    {
        return network.has_node(name)
            && (network.uptree_branch(name).has_value()
                || !network.downtree_branches(name).empty());
    }
} // namespace detail

/// @brief  Net gas consumption (GCONSUMP consumption minus import, SI units)
///         to remove from the flow at each node of a production network.
///
/// The node at which a group's consumption and import apply depends on
/// GCONSUMP item 4:
///   - 'NO-NODES': not applied to the network.
///   - Named node: applied at that node, whether or not it is a source
///     (leaf) node.  Ignored if the node is not part of the network.
///   - Defaulted: applied at the nearest network node at or above the group
///     in the group tree, but only if that node is a source node.  This
///     follows the source node rates, which include the rates of subordinate
///     groups scaled by their network efficiency factors.
template<typename Scalar>
std::map<std::string, Scalar>
networkGasConsumptionRates(const Network::ExtNetwork& network,
                           const ScheduleState& sched_state,
                           const SummaryState& summary_state)
{
    std::map<std::string, Scalar> node_rates;
    if (!network.active()) {
        return node_rates;
    }

    const auto& gconsump = sched_state.gconsump();
    for (const auto& group_name : gconsump.group_names()) {
        const auto gc = gconsump.get(group_name, summary_state);
        const auto net_rate = static_cast<Scalar>(gc.consumption_rate - gc.import_rate);
        if (net_rate == Scalar{0} || gc.network_node == GConSump::NO_NODES) {
            continue;
        }

        if (!gc.network_node.empty()) {
            if (detail::isConnectedNetworkNode(network, gc.network_node)) {
                node_rates[gc.network_node] += net_rate;
            }
            continue;
        }

        Scalar efficiency = 1.0;
        std::string name = group_name;
        while (sched_state.groups.has(name)) {
            if (detail::isConnectedNetworkNode(network, name)) {
                if (network.downtree_branches(name).empty()) {
                    node_rates[name] += efficiency * net_rate;
                }
                break;
            }
            if (name == "FIELD") {
                break;
            }
            const auto& group = sched_state.groups(name);
            efficiency *= group.getGroupEfficiencyFactor(/*network=*/true);
            name = group.parent();
        }
    }

    return node_rates;
}

/// @brief  Helper class to insulate the NetworkPressureComputation class from
///         the differences between production and injection VFP tables.
template<typename Scalar, typename IndexTraits, typename VfpProperties>
struct NetworkVfpPressureCalculator;

// Production specialization.
template<typename Scalar, typename IndexTraits>
struct NetworkVfpPressureCalculator<Scalar, IndexTraits, VFPProdProperties<Scalar>>
{
    static void prepareRates(std::vector<Scalar>& rates)
    {
        // Network rates are positive, while production VFP expects negative rates.
        std::ranges::transform(rates, rates.begin(), [](const auto r) { return -r; });
    }

    template <class GroupState>
    static bool hasLeafNodeRate(const GroupState& group_state,
                                const std::string& node)
    {
        return group_state.has_network_leaf_node_production_rates(node);
    }

    template <class GroupState>
    static const std::vector<Scalar>
    leafNodeRate(const GroupState& group_state,
                 const std::string& node)
    {
        return group_state.network_leaf_node_production_rates(node);
    }

    template<typename Branch>
    static NetworkBranchPressure<Scalar> compute(const VFPProdProperties<Scalar>& vfp_props,
                                                 const int table_id,
                                                 std::vector<Scalar> rates,
                                                 Scalar up_press,
                                                 const Branch& upbranch,
                                                 const UnitSystem& unit_system)
    {
        // NB! ALQ in extended network is never implicitly the gas lift rate (GRAT), i.e., the
        //     gas lift rates only enters the network pressure calculations through the rates
        //     (e.g., in GOR calculations) unless a branch ALQ is set in BRANPROP.
        const auto& table = vfp_props.getTable(table_id);
        const auto alq_type = table.getALQType();
        const auto dimension = VFPProdTable::ALQDimension(alq_type, unit_system);
        const Scalar alq = upbranch.alq_value(dimension).value_or(0.0);

        NetworkBranchPressure<Scalar> result;
        // Preserve the established production-network behaviour. Production VFP
        // tables have historically been extrapolated outside their axes, and
        // existing production cases rely on that when the result remains valid.
        result.clamped = false;
        result.pressure = vfp_props.bhp(table_id,
                                        rates[IndexTraits::waterPhaseIdx],
                                        rates[IndexTraits::oilPhaseIdx],
                                        rates[IndexTraits::gasPhaseIdx],
                                        up_press,
                                        alq,
                                        0.0, // explicit_wfr
                                        0.0, // explicit_gfr
                                        false); // use_expvfp we dont support explicit lookup
        result.valid = result.pressure > unit::atm;
        return result;
    }
};

// Injection specialization.
template<typename Scalar, typename IndexTraits>
struct NetworkVfpPressureCalculator<Scalar, IndexTraits, VFPInjProperties<Scalar>>
{
    static void prepareRates(std::vector<Scalar>&)
    {
    }

    template <class GroupState>
    static bool hasLeafNodeRate(const GroupState& group_state,
                                const std::string& node)
    {
        return group_state.has_network_leaf_node_injection_rates(node);
    }

    template <class GroupState>
    static const std::vector<Scalar>
    leafNodeRate(const GroupState& group_state,
                 const std::string& node)
    {
        return group_state.network_leaf_node_injection_rates(node);
    }

    template<typename Branch>
    static NetworkBranchPressure<Scalar> compute(const VFPInjProperties<Scalar>& vfp_props,
                                                 const int table_id,
                                                 std::vector<Scalar> rates,
                                                 Scalar up_press,
                                                 const Branch&,
                                                 const UnitSystem&)
    {
        NetworkBranchPressure<Scalar> result;
        result.clamped = detail::clampToTableAxes<Scalar, IndexTraits>(vfp_props.getTable(table_id), rates, up_press);
        result.pressure = vfp_props.bhp(table_id,
                                        rates[IndexTraits::waterPhaseIdx],
                                        rates[IndexTraits::oilPhaseIdx],
                                        rates[IndexTraits::gasPhaseIdx],
                                        up_press);
        result.valid = result.pressure > unit::atm;
        return result;
    }
};

/// @brief Whether the pressure of a node follows from one of the overridden nodes (see the
///        terminal pressure overrides of NetworkPressureComputation): the node itself is
///        overridden, or the nodes above it lead to one without crossing a node that has a
///        fixed pressure of its own.  Such a node has a fixed pressure that no override
///        reaches through it, so the nodes below it do not follow the overridden node above.
template<typename Scalar>
bool nodeFollowsOverriddenNode(const Network::ExtNetwork& network,
                               std::string node,
                               const std::map<std::string, Scalar>& overrides)
{
    // The branches have no loops.
    while (true) {
        if (overrides.count(node) > 0) {
            return true;
        }
        if (network.node(node).terminal_pressure().has_value()) {
            return false;
        }
        const auto branch = network.uptree_branch(node);
        if (!branch.has_value()) {
            return false;
        }
        node = branch->uptree_node();
    }
}

/// @brief  Class to compute network pressures using VFP tables, given flow rates
///         for each group and fixed pressures at network roots.
///         Optionally, the ALQ values from wells can be included in the rates.
template<typename GenericWellModel, typename VfpProperties, typename Communication = Parallel::Communication>
class NetworkPressureComputation
{
public:
    /// @param well_model Well model to compute for
    /// @param network Network to compute for
    /// @param vfp_props VFP properties
    /// @param unit_system Unit system to use
    /// @param report_step_idx Report step index
    /// @param comm Parallel communication helper
    /// @param terminal_pressure_overrides Forced terminal pressure values
    /// @param node_gas_consumption Net gas rate (consumption minus import, SI
    ///        units) to remove from the flow at each node, see
    ///        networkGasConsumptionRates().  Applies to production networks.
    /// @param leaf_inflows Flow into the leaf nodes by canonical phase index,
    ///        see leafInflows().  Default: from the rates in the group state.
    NetworkPressureComputation(const GenericWellModel& well_model,
                               const Network::ExtNetwork& network,
                               const VfpProperties& vfp_props,
                               const UnitSystem& unit_system,
                               const int report_step_idx,
                               const Communication& comm,
                               const std::map<std::string, typename GenericWellModel::Scalar>*
                                   terminal_pressure_overrides = nullptr,
                               std::map<std::string, typename GenericWellModel::Scalar>
                                   node_gas_consumption = {},
                               const std::map<std::string, std::vector<typename GenericWellModel::Scalar>>*
                                   leaf_inflows = nullptr)
        : well_model_(well_model)
        , network_(network)
        , vfp_props_(vfp_props)
        , unit_system_(unit_system)
        , report_step_idx_(report_step_idx)
        , comm_(comm)
        , terminal_pressure_overrides_(terminal_pressure_overrides)
        , node_gas_consumption_(std::move(node_gas_consumption))
        , leaf_inflows_(leaf_inflows)
    {
    }

    using Scalar = typename GenericWellModel::Scalar;
    using IndexTraits = GenericWellModel::IndexTraits;
    std::pair<std::map<std::string, Scalar>, std::map<std::string, data::BranchData>> run()
    {
        for (const auto& root : topRoots()) {
            // Fixed pressure nodes of the network are the roots of trees.
            // Leaf nodes must correspond to groups in the group structure.
            // Let us first find all leaf nodes of the network. We also
            // create a vector of all nodes, ordered so that a child is
            // always after its parent.
            const auto [root_to_child_nodes, leaf_nodes] = collectTreeNodes(root);

            // Starting with the leaf nodes of the network, get the flow rates
            // from the corresponding groups.
            auto node_inflows = initializeLeafInflows(leaf_nodes);

            // Accumulate flow rates in the network, towards the roots.
            // Note that a root (i.e. fixed pressure node) can still be
            // contributing flow towards other nodes in the network, i.e.
            // a node can be the root of a subtree.
            accumulateInflows(root_to_child_nodes, node_inflows);

            // Going the other way (from roots to leafs), calculate the pressure
            // at each node using VFP tables and rates.
            computeNodePressures(root_to_child_nodes, node_inflows);

#ifdef OPM_NETWORK_PRESSURE_TRACE
            // Off unless the macro is defined: this builds a string per node per
            // sub-iteration per domain, whether or not the log keeps it.
            OpmLog::debug("Network pressure computation completed for root " + root + ". Node pressures:");
            for (const auto& [node, pressure] : node_pressures_) {
                OpmLog::debug("Network node " + node + " pressure: " + std::to_string(pressure/1e5) + " bar");
            }
            OpmLog::debug("Node inflows:");
            for (const auto& [node, inflows] : node_inflows) {
                OpmLog::debug("Network node " + node + " inflows: "
                    + std::to_string(inflows[0]*86400) + ", " + std::to_string(inflows[1]*86400) + ", " + std::to_string(inflows[2]*86400));
            }
#endif

        }

        return {node_pressures_, branch_data_};
    }

    /// Nodes whose pressure could not be computed from the VFP tables (and their
    /// descendants). Their entries in the pressure map are placeholders (the upstream
    /// pressure) and must not be used as node pressures.
    const std::set<std::string>& invalidNodes() const
    {
        return invalid_nodes_;
    }

    /// Flow into the leaf nodes from the rates in the group state, by canonical
    /// phase index, with the lift gas of the nodes that ask for it.  Must be
    /// called on all ranks.
    std::map<std::string, std::vector<Scalar>> leafInflows() const
    {
        std::map<std::string, std::vector<Scalar>> inflows;
        for (const auto& root : topRoots()) {
            inflows.merge(initializeLeafInflows(collectTreeNodes(root).second));
        }
        return inflows;
    }

private:
    /// Fixed pressure nodes from which to start the pressure computation.
    ///
    /// A fixed pressure node may itself be downtree of another fixed
    /// pressure node.  Starting from the uppermost fixed pressure node of
    /// each chain ensures that the pressure of a node is known before the
    /// branches below it are processed.  Nodes above the uppermost fixed
    /// pressure node carry no flow of consequence and are not visited.
    std::vector<std::string> topRoots() const
    {
        std::vector<std::string> top_roots;
        for (const auto& root : network_.roots()) {
            auto top = root.get().name();
            auto visited = std::set<std::string>{top};
            auto node = top;
            while (const auto upbranch = network_.uptree_branch(node)) {
                node = upbranch->uptree_node();
                if (!visited.insert(node).second) {
                    break; // Loop of branches, rejected at parse time.
                }
                if (network_.node(node).terminal_pressure().has_value()) {
                    top = node;
                }
            }
            if (std::ranges::find(top_roots, top) == top_roots.end()) {
                top_roots.push_back(top);
            }
        }
        return top_roots;
    }

    std::pair<std::vector<std::string>, std::set<std::string>>
    collectTreeNodes(const std::string& root) const
    {
        std::stack<std::string> children;
        std::set<std::string> leaf_nodes;
        std::vector<std::string> root_to_child_nodes;
        children.push(root);
        while (!children.empty()) {
            const auto node = children.top();
            children.pop();
            root_to_child_nodes.push_back(node);
            auto branches = network_.downtree_branches(node);
            if (branches.empty()) {
                leaf_nodes.insert(node);
            }
            for (const auto& branch : branches) {
                children.push(branch.downtree_node());
            }
        }

        assert(children.empty());
        return {root_to_child_nodes, leaf_nodes};
    }

    std::map<std::string, std::vector<Scalar>>
    initializeLeafInflows(const std::set<std::string>& leaf_nodes) const
    {
        std::map<std::string, std::vector<Scalar>> node_inflows;
        const std::vector<Scalar> zero_rates(3, 0.0);

        for (const auto& node : leaf_nodes) {
            if (leaf_inflows_) {
                const auto it = leaf_inflows_->find(node);
                node_inflows[node] = it != leaf_inflows_->end() ? it->second : zero_rates;
                continue;
            }

            // Guard against empty leaf nodes (may not be present in GRUPTREE).
            // Use the domain-correct check so injection networks query the injection
            // rate map rather than the production rate map (which is always empty for
            // pure injection groups, causing zero-rate pressure calculations).
            using Calc = NetworkVfpPressureCalculator<Scalar, IndexTraits, VfpProperties>;
            if (!Calc::hasLeafNodeRate(well_model_.groupStateHelper().groupState(), node)) {
                node_inflows[node] = zero_rates;
                continue;
            }

            node_inflows[node] = canonicalRates(Calc::leafNodeRate(well_model_.groupStateHelper().groupState(),
                                                                   node));
            if (network_.node(node).add_gas_lift_gas()) {
                addGasLiftGas(node, node_inflows[node]);
            }
        }

        return node_inflows;
    }

    /// Leaf node rates are stored with one entry per active phase, while the
    /// rates in this class are addressed by canonical phase index (water,
    /// oil, gas). Expand to three entries, with a zero rate for each phase
    /// that is not active in the run.
    std::vector<Scalar> canonicalRates(const std::vector<Scalar>& active_rates) const
    {
        const auto& pu = well_model_.groupStateHelper().phaseUsage();
        assert(active_rates.size() == pu.numActivePhases());
        std::vector<Scalar> rates(3, 0.0);
        for (unsigned phase = 0; phase < pu.numActivePhases(); ++phase) {
            rates[pu.activeToCanonicalPhaseIdx(phase)] = active_rates[phase];
        }
        return rates;
    }

    void addGasLiftGas(const std::string& node,
                       std::vector<Scalar>& rates) const
    {
        const auto& group = well_model_.schedule().getGroup(node, report_step_idx_);
        const auto& well_state = well_model_.groupStateHelper().wellState();
        Scalar alq = 0.0;
        // Add gas lift from all wells on this process
        for (const std::string& wellname : group.wells()) {
            const Well& well = well_model_.schedule().getWell(wellname, report_step_idx_);
            if (well.isInjector() || !well_state.isOpen(wellname)) {
                continue;
            }

            const Scalar efficiency = well.getEfficiencyFactor(/*network*/ true)
                * well_state.getGlobalEfficiencyScalingFactor(wellname);
            const auto& well_index = well_state.index(wellname);
            if (well_index.has_value() &&
                well_state.wellIsOwned(well_index.value(), wellname))
            {
                alq += well_state.well(wellname).alq_state.get() * efficiency;
            }
        }
        // Sum ALQ across all processes to get total ALQ for the node.
        // Note that communication is required here since each
        // process has different wells, and the loop above therefore
        // only considers local wells.
        // However, all processes have all groups and their rates available,
        // so we do not need to communicate those.
        alq = comm_.sum(alq);
        // A reservoir coupling master group has no wells here; its lift gas is
        // the one reported by the slave.  It is the same on all ranks, so it is
        // added after the communication.
        const auto& helper = well_model_.groupStateHelper();
        if constexpr (requires { helper.reservoirCouplingMasterGroupGasLiftRate(group, true); }) {
            alq += helper.reservoirCouplingMasterGroupGasLiftRate(group, /*network=*/true);
        }
        // Only add satellite production once for parallel runs
        // (i.e. add after communication)
        if (group.hasSatelliteProduction()) {
            const auto gsrate = this->well_model_
                .schedule()[this->report_step_idx_]
                .satelliteProduction(node)
                .getRate(GSatProd::Rate::GLift, this->well_model_.summaryState());

            alq += static_cast<Scalar>(gsrate);
        }

        rates[IndexTraits::gasPhaseIdx] += alq;
    }

    /// Remove the net gas consumption at a node from the flow leaving it.
    /// The gas rate is limited below by zero, since a branch cannot carry
    /// more gas out of a node than the node receives (or imports).
    void applyGasConsumption(const std::string& node,
                             std::vector<Scalar>& rates) const
    {
        const auto it = node_gas_consumption_.find(node);
        if (it == node_gas_consumption_.end()) {
            return;
        }
        if (rates.empty()) {
            rates.assign(3, 0.0);
        }
        if (rates.size() <= static_cast<std::size_t>(IndexTraits::gasPhaseIdx)) {
            return;
        }
        auto& gas_rate = rates[IndexTraits::gasPhaseIdx];
        gas_rate = std::max(gas_rate - it->second, Scalar{0});
    }

    void accumulateInflows(const std::vector<std::string>& root_to_child_nodes,
                           std::map<std::string, std::vector<Scalar>>& node_inflows) const
    {
        const auto child_to_root_nodes = std::ranges::reverse_view(root_to_child_nodes);

        // A node comes after all of its descendants in this order, so its
        // inflow is complete when it is visited.
        for (const auto& node : child_to_root_nodes) {
            applyGasConsumption(node, node_inflows[node]);
            const auto upbranch = network_.uptree_branch(node);
            if (!upbranch) {
                continue;
            }
            std::vector<Scalar>& up = node_inflows[(*upbranch).uptree_node()];
            const std::vector<Scalar>& down = node_inflows[node];
            // NEFAC support
            const Scalar efficiency = network_.node(node).efficiency();
            if (up.empty()) {
                up = std::vector<Scalar>(down.size(), 0.0);
            }
            assert(up.size() == down.size());
            for (std::size_t ii = 0; ii < up.size(); ++ii) {
                up[ii] += efficiency * down[ii];
            }
        }
    }

    void computeNodePressures(const std::vector<std::string>& root_to_child_nodes,
                              const std::map<std::string, std::vector<Scalar>>& node_inflows)
    {
        for (const auto& node : root_to_child_nodes) {
            // Do not traverse subtree more than once
            if (node_pressures_.find(node) != node_pressures_.end()) {
                continue;
            }

            auto terminal_pressure = network_.node(node).terminal_pressure();
            if (terminal_pressure && terminal_pressure_overrides_) {
                // The pressure of a fixed-pressure node can be imposed from outside, by a
                // reservoir coupling master; the nodes below it follow from it.
                if (const auto it = terminal_pressure_overrides_->find(node);
                    it != terminal_pressure_overrides_->end()) {
                    terminal_pressure = it->second;
                }
            }
            const auto upbranch = network_.uptree_branch(node);
            assert(upbranch || terminal_pressure); // If not root, must have uptree branch, and if root, must have terminal pressure.
            using Calc = NetworkVfpPressureCalculator<Scalar, IndexTraits, VfpProperties>;

            if (terminal_pressure) {
                node_pressures_[node] = *terminal_pressure;
                const auto up_it = upbranch
                    ? node_pressures_.find((*upbranch).uptree_node())
                    : node_pressures_.end();
                if (up_it != node_pressures_.end()) {
                    // If terminal pressure is specified on a non-root node, we still want to calculate the branch data for the uptree branch.
                    const Scalar up_press = up_it->second;
                    auto rates = node_inflows.at(node);
                    branch_data_.try_emplace(node,
                                             *terminal_pressure - up_press,
                                             rates[IndexTraits::oilPhaseIdx],
                                             rates[IndexTraits::waterPhaseIdx],
                                             rates[IndexTraits::gasPhaseIdx]);
                } else {
                    // Root node with terminal pressure and either no uptree branch or an uptree
                    // node without a pressure of its own, inserting a zero-valued placeholder.
                    branch_data_.emplace(node, data::BranchData{0.0, 0.0, 0.0, 0.0});
                }
                continue;
            }

            const std::string& up_node = (*upbranch).uptree_node();
            const Scalar up_press = node_pressures_[up_node];
            // Descendants of a node without a valid pressure have none either.
            if (invalid_nodes_.count(up_node) > 0) {
                invalid_nodes_.insert(node);
            }
            const auto vfp_table = (*upbranch).vfp_table();
            if (!vfp_table) {
                // Table number specified as 9999 in the deck, no pressure loss.
                if (network_.node(node).as_choke()) {
                    // Node pressure is set to the group THP.
                    node_pressures_[node] = well_model_.groupStateHelper().groupState().well_group_thp(node);
                } else {
                    node_pressures_[node] = up_press;
                }
                auto rates = node_inflows.at(node);
                branch_data_.try_emplace(node,
                                         node_pressures_[node] - up_press,
                                         rates[IndexTraits::oilPhaseIdx],
                                         rates[IndexTraits::waterPhaseIdx],
                                         rates[IndexTraits::gasPhaseIdx]);
                continue;
            }

            OPM_TIMEBLOCK(NetworkVfpCalculations);
            auto rates = node_inflows.at(node);
            assert(rates.size() == 3);
            Calc::prepareRates(rates);
            const auto branch = Calc::compute(vfp_props_, *vfp_table, rates, up_press, *upbranch, unit_system_);
            // An invalid lookup (zero-filled table cells) gets the upstream pressure as a
            // placeholder so downstream lookups stay in range; callers must consult invalidNodes().
            const Scalar node_pressure = branch.valid ? branch.pressure : up_press;
            if (!branch.valid) {
                invalid_nodes_.insert(node);
            }
            if (!branch.valid || branch.clamped) {
                OpmLog::debug(fmt::format("Network branch {} -> {}: VFP table {} {} at rates ({:.4g}, {:.4g}, {:.4g}) sm3/d, "
                                          "upstream pressure {:.2f} bar",
                                          up_node, node, *vfp_table,
                                          branch.valid ? "lookup clamped to the table axes" : "has no solution",
                                          rates[IndexTraits::waterPhaseIdx] * unit::day,
                                          rates[IndexTraits::oilPhaseIdx] * unit::day,
                                          rates[IndexTraits::gasPhaseIdx] * unit::day,
                                          up_press / unit::barsa));
            }
            node_pressures_[node] = node_pressure;
            // Prefer inserting after computing the pressure, hence negating rates
            branch_data_.try_emplace(node,
                                     node_pressure - up_press,
                                     -rates[IndexTraits::oilPhaseIdx],
                                     -rates[IndexTraits::waterPhaseIdx],
                                     -rates[IndexTraits::gasPhaseIdx]);
        }
    }

    const GenericWellModel& well_model_;
    const Network::ExtNetwork& network_;
    const VfpProperties& vfp_props_;
    const UnitSystem& unit_system_;
    const int report_step_idx_;
    const Communication& comm_;
    const std::map<std::string, Scalar>* terminal_pressure_overrides_;
    std::map<std::string, Scalar> node_gas_consumption_;
    const std::map<std::string, std::vector<Scalar>>* leaf_inflows_;
    std::map<std::string, Scalar> node_pressures_;
    std::map<std::string, data::BranchData> branch_data_;
    std::set<std::string> invalid_nodes_;
};

} // namespace Opm

#endif // OPM_BLACKOIL_WELL_MODEL_NETWORK_PRESSURE_COMPUTATION_HPP
