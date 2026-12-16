// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/

#include <config.h>
#include <opm/models/blackoil/blackoilsolventparams.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Phase.hpp>
#include <opm/input/eclipse/EclipseState/Runspec.hpp>
#include <opm/input/eclipse/EclipseState/SimulationConfig/SimulationConfig.hpp>
#include <opm/input/eclipse/EclipseState/Tables/SsfnTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/Tabdims.hpp>
#include <opm/input/eclipse/EclipseState/Tables/Sof2Table.hpp>
#include <opm/input/eclipse/EclipseState/Tables/MsfnTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/PmiscTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/MiscTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/SorwmisTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/SgcwmisTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TlpmixpaTable.hpp>

#include <fmt/format.h>

#include <cstddef>
#include <stdexcept>

namespace {

template<bool enableSolvent>
void verifyState(const Opm::EclipseState& eclState)
{
    // some sanity checks: if solvents are enabled, the SOLVENT keyword must be
    // present, if solvents are disabled the keyword must not be present.
    if constexpr (enableSolvent) {
        if (!eclState.runspec().phases().active(Opm::Phase::SOLVENT)) {
            throw std::runtime_error("Non-trivial solvent treatment requested at compile "
                                     "time, but the deck does not contain the SOLVENT keyword");
        }
    } else {
        if (eclState.runspec().phases().active(Opm::Phase::SOLVENT)) {
            throw std::runtime_error("Solvent treatment disabled at compile time, but the deck "
                                     "contains the SOLVENT keyword");
        }
    }
}

}

namespace Opm {

template<class Scalar>
template<bool enableSolvent>
void BlackOilSolventParams<Scalar>::
initFromState(const EclipseState& eclState, const Schedule& schedule)
{
    verifyState<enableSolvent>(eclState);
    if (!eclState.runspec().phases().active(Phase::SOLVENT)) {
        return; // solvent treatment is supposed to be disabled
    }

    // None of the simulators with SOLVENT is compiled with vaporized water.
    if (eclState.getSimulationConfig().hasVAPWAT()) {
        OpmLog::warning("VAPWAT is not supported with SOLVENT and has no effect: "
                        "no water vaporizes into the gas phase");
    }

    setupPvts(eclState, schedule);
    processDiffusion(eclState);
    processSsfn(eclState);

    const auto& tableManager = eclState.getTableManager();

    // initialize the objects needed for miscible solvent and oil simulations
    isMiscible_ = false;
    if (!tableManager.getMiscTables().empty()) {
        isMiscible_ = true;
        processSof2(eclState);
        processMisc(eclState);
        processPmisc(eclState);
        processMsfn(eclState);
        processSorwmis(eclState);
        processSgcwmis(eclState);
        processTlmixpar(eclState);
        processTlpmixpa(eclState);
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
setNumSatRegions(unsigned numRegions)
{
    ssfnKrg_.resize(numRegions);
    ssfnKrs_.resize(numRegions);
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
setMsfn(unsigned satRegionIdx,
        const TabulatedFunction& msfnKrsg,
        const TabulatedFunction& msfnKro)
{
    msfnKrsg_[satRegionIdx] = msfnKrsg;
    msfnKro_[satRegionIdx] = msfnKro;
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
setupPvts(const EclipseState& eclState,
          const Schedule& schedule)
{
    co2sol_ = eclState.runspec().co2Sol();
    h2sol_ = eclState.runspec().h2Sol();

    if (co2sol_ && h2sol_) {
        throw std::runtime_error("CO2SOL and H2SOL can not be used together");
    }

    if (co2sol_ || h2sol_) {
        if (co2sol_) {
            co2GasPvt_.initFromState(eclState, schedule);
            brineCo2Pvt_.initFromState(eclState, schedule);
        }
        else {
            h2GasPvt_.initFromState(eclState, schedule);
            brineH2Pvt_.initFromState(eclState, schedule);
        }
        if (eclState.getSimulationConfig().hasDISGASW()) {
            rsSolw_active_ = true;
        }
    }
    else {
        solventPvt_.initFromState(eclState, schedule);
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processDiffusion(const EclipseState& eclState)
{
    if (!eclState.getSimulationConfig().isDiffusive()) {
        return;
    }

    const bool oilActive = eclState.runspec().phases().active(Phase::OIL);
    if (!co2sol_ && !h2sol_) {
        // Without an oil phase, there would be no diffusion at all.
        if (!oilActive) {
            throw std::runtime_error("DIFFUSE with SOLVENT requires CO2SOL or H2SOL "
                                     "in gas-water runs");
        }
        return;
    }

    const auto& tableManager = eclState.getTableManager();
    const auto& diffcgas = tableManager.getDiffusionCoefficientGasTable();
    // The parser rejects DIFFCGAS together with DIFFAWAT or DIFFAGAS, so a gas table
    // with mass-fraction input comes from DIFFAGAS. EclipseState does not record which
    // keyword filled the table, only that DIFFAWAT or DIFFAGAS is present (also when
    // that parser check is relaxed); neither is used by this model.
    if (!diffcgas.empty() && !tableManager.diffMoleFraction()) {
        throw std::runtime_error("Diffusion coefficients for mass fractions (DIFFAWAT, DIFFAGAS) "
                                 "are not supported with CO2SOL or H2SOL, use DIFFCGAS");
    }
    if (diffcgas.empty()) {
        if (oilActive) {
            // DIFFC may still give diffusion between the oil and gas components
            OpmLog::warning("DIFFUSE with CO2SOL or H2SOL: no DIFFCGAS, "
                            "so no diffusion between gas and solvent");
            return;
        }
        throw std::runtime_error("DIFFUSE with CO2SOL or H2SOL requires DIFFCGAS: "
                                 "the diffusion coefficient between gas and solvent");
    }
    if (!oilActive && !tableManager.getDiffusionCoefficientTable().empty()) {
        OpmLog::warning("DIFFC has no effect in gas-water runs, "
                        "DIFFCGAS gives the diffusion between gas and solvent");
    }
    const std::size_t numPvtRegions = tableManager.getTabdims().getNumPVTTables();
    if (diffcgas.size() != numPvtRegions) {
        throw std::runtime_error(fmt::format("Table sizes mismatch. DIFFCGAS: {}, NumRegions: {}",
                                             diffcgas.size(), numPvtRegions));
    }

    // The table is named for CO2STORE. The first item is the binary diffusion
    // coefficient of the gas component and CO2 or H2, here the hydrocarbon gas and
    // the solvent. The second item, water vapour in gas, is not used: the solvent
    // model has no vaporized water.
    diffusionCoefficient_.resize(numPvtRegions);
    bool waterInGasGiven = false;
    for (std::size_t regionIdx = 0; regionIdx < numPvtRegions; ++regionIdx) {
        diffusionCoefficient_[regionIdx] = diffcgas[regionIdx].co2_in_gas;
        waterInGasGiven = waterInGasGiven || diffcgas[regionIdx].h2o_in_gas != 0.0;
    }
    if (waterInGasGiven) {
        OpmLog::warning("DIFFCGAS item 2 (water in gas) has no effect with SOLVENT, "
                        "item 1 is the diffusion coefficient between gas and solvent");
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processSsfn(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    // initialize the objects which deal with the SSFN keyword
    const auto& ssfnTables = tableManager.getSsfnTables();
    const unsigned numSatRegions = tableManager.getTabdims().getNumSatTables();
    setNumSatRegions(numSatRegions);
    for (unsigned satRegionIdx = 0; satRegionIdx < numSatRegions; ++satRegionIdx) {
        const auto& ssfnTable = ssfnTables.template getTable<SsfnTable>(satRegionIdx);
        ssfnKrg_[satRegionIdx].setXYContainers(ssfnTable.getSolventFractionColumn(),
                                               ssfnTable.getGasRelPermMultiplierColumn(),
                                               /*sortInput=*/true);
        ssfnKrs_[satRegionIdx].setXYContainers(ssfnTable.getSolventFractionColumn(),
                                               ssfnTable.getSolventRelPermMultiplierColumn(),
                                               /*sortInput=*/true);
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processSof2(const EclipseState& eclState)
{
    // miscible hydrocarbon relative permeability wrt water
    const auto& tableManager = eclState.getTableManager();
    const auto& sof2Tables = tableManager.getSof2Tables();
    const unsigned numSatRegions = tableManager.getTabdims().getNumSatTables();
    if (!sof2Tables.empty()) {
        // resize the attributes of the object
        sof2Krn_.resize(numSatRegions);
        for (unsigned satRegionIdx = 0; satRegionIdx < numSatRegions; ++satRegionIdx) {
            const auto& sof2Table = sof2Tables.template getTable<Sof2Table>(satRegionIdx);
            sof2Krn_[satRegionIdx].setXYContainers(sof2Table.getSoColumn(),
                                                   sof2Table.getKroColumn(),
                                                   /*sortInput=*/true);
        }
    }
    else if (eclState.runspec().phases().active(Phase::OIL)) {
        throw std::runtime_error("SOF2 must be specified in MISCIBLE (SOLVENT and OIL) runs\n");
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processMisc(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const auto& miscTables = tableManager.getMiscTables();
    const unsigned numMiscRegions = 1;
    if (!miscTables.empty()) {
        assert(numMiscRegions == miscTables.size());

        // resize the attributes of the object
        misc_.resize(numMiscRegions);
        for (unsigned miscRegionIdx = 0; miscRegionIdx < numMiscRegions; ++miscRegionIdx) {
            const auto& miscTable = miscTables.template getTable<MiscTable>(miscRegionIdx);

            // solventFraction = Ss / (Ss + Sg);
            const auto& solventFraction = miscTable.getSolventFractionColumn();
            const auto& misc = miscTable.getMiscibilityColumn();
            misc_[miscRegionIdx].setXYContainers(solventFraction, misc);
        }
    }
    else {
        throw std::runtime_error("MISC must be specified in MISCIBLE (SOLVENT) runs\n");
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processPmisc(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const unsigned numMiscRegions = 1;

    // resize the attributes of the object
    pmisc_.resize(numMiscRegions);
    const auto& pmiscTables = tableManager.getPmiscTables();
    if (!pmiscTables.empty()) {
        assert(numMiscRegions == pmiscTables.size());

        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            const auto& pmiscTable = pmiscTables.template getTable<PmiscTable>(regionIdx);

            // Copy data
            const auto& po = pmiscTable.getOilPhasePressureColumn();
            const auto& pmisc = pmiscTable.getMiscibilityColumn();

            pmisc_[regionIdx].setXYContainers(po, pmisc);
        }
    }
    else {
        const std::vector<double> x = {0.0,1.0e20};
        const std::vector<double> y = {1.0,1.0};
        const TabulatedFunction constant = TabulatedFunction(2, x, y);
        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            pmisc_[regionIdx] = constant;
        }
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processMsfn(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const unsigned numSatRegions = tableManager.getTabdims().getNumSatTables();

    // miscible relative permeability multipleiers
    msfnKrsg_.resize(numSatRegions);
    msfnKro_.resize(numSatRegions);
    const auto& msfnTables = tableManager.getMsfnTables();
    if (!msfnTables.empty()) {
        assert(numSatRegions == msfnTables.size());

        for (unsigned regionIdx = 0; regionIdx < numSatRegions; ++regionIdx) {
            const MsfnTable& msfnTable = msfnTables.template getTable<MsfnTable>(regionIdx);

            // Copy data
            // Ssg = Ss + Sg;
            const auto& Ssg = msfnTable.getGasPhaseFractionColumn();
            const auto& krsg = msfnTable.getGasSolventRelpermMultiplierColumn();
            const auto& kro = msfnTable.getOilRelpermMultiplierColumn();

            msfnKrsg_[regionIdx].setXYContainers(Ssg, krsg);
            msfnKro_[regionIdx].setXYContainers(Ssg, kro);
        }
    }
    else {
        const std::vector<double> x = {0.0,1.0};
        const std::vector<double> y = {1.0,0.0};
        const TabulatedFunction unit = TabulatedFunction(2, x, x);
        const TabulatedFunction invUnit = TabulatedFunction(2, x, y);

        for (unsigned regionIdx = 0; regionIdx < numSatRegions; ++regionIdx) {
            setMsfn(regionIdx, unit, invUnit);
        }
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processSorwmis(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const unsigned numMiscRegions = 1;
    sorwmis_.resize(numMiscRegions);
    const auto& sorwmisTables = tableManager.getSorwmisTables();
    if (!sorwmisTables.empty()) {
        assert(numMiscRegions == sorwmisTables.size());

        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            const auto& sorwmisTable = sorwmisTables.template getTable<SorwmisTable>(regionIdx);

            // Copy data
            const auto& sw = sorwmisTable.getWaterSaturationColumn();
            const auto& sorwmis = sorwmisTable.getMiscibleResidualOilColumn();

            sorwmis_[regionIdx].setXYContainers(sw, sorwmis);
        }
    }
    else {
        // default
        const std::vector<double> x = {0.0,1.0};
        const std::vector<double> y = {0.0,0.0};
        const TabulatedFunction zero = TabulatedFunction(2, x, y);
        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            sorwmis_[regionIdx] = zero;
        }
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processSgcwmis(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const unsigned numMiscRegions = 1;

    // resize the attributes of the object
    sgcwmis_.resize(numMiscRegions);
    const auto& sgcwmisTables = tableManager.getSgcwmisTables();
    if (!sgcwmisTables.empty()) {
        assert(numMiscRegions == sgcwmisTables.size());

        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            const auto& sgcwmisTable = sgcwmisTables.template getTable<SgcwmisTable>(regionIdx);

            // Copy data
            const auto& sw = sgcwmisTable.getWaterSaturationColumn();
            const auto& sgcwmis = sgcwmisTable.getMiscibleResidualGasColumn();

            sgcwmis_[regionIdx].setXYContainers(sw, sgcwmis);
        }
    }
    else {
        // default
        const std::vector<double> x = {0.0,1.0};
        const std::vector<double> y = {0.0,0.0};
        const TabulatedFunction zero = TabulatedFunction(2, x, y);
        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            sgcwmis_[regionIdx] = zero;
        }
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processTlmixpar(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const unsigned numMiscRegions = 1;
    const auto& tlmixpar = tableManager.getTLMixpar();
    if (!tlmixpar.empty()) {
        // resize the attributes of the object
        tlMixParamViscosity_.resize(numMiscRegions);
        tlMixParamDensity_.resize(numMiscRegions);

        assert(numMiscRegions == tlmixpar.size());
        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            const auto& tlp = tlmixpar[regionIdx];
            tlMixParamViscosity_[regionIdx] = tlp.viscosity_parameter;
            tlMixParamDensity_[regionIdx] = tlp.density_parameter;
        }
    }
    else {
        throw std::runtime_error("TLMIXPAR must be specified in MISCIBLE (SOLVENT) runs\n");
    }
}

template<class Scalar>
void BlackOilSolventParams<Scalar>::
processTlpmixpa(const EclipseState& eclState)
{
    const auto& tableManager = eclState.getTableManager();
    const unsigned numMiscRegions = 1;
    const auto& tlpmixparTables = tableManager.getTlpmixpaTables();

    // resize the attributes of the object
    tlPMixTable_.resize(numMiscRegions);
    if (!tableManager.getTlpmixpaTables().empty()) {
        assert(numMiscRegions == tlpmixparTables.size());
        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            const auto& tlpmixparTable = tlpmixparTables.template getTable<TlpmixpaTable>(regionIdx);

            // Copy data
            const auto& po = tlpmixparTable.getOilPhasePressureColumn();
            const auto& tlpmixpa = tlpmixparTable.getMiscibilityColumn();

            tlPMixTable_[regionIdx].setXYContainers(po, tlpmixpa);
        }
    }
    else {
        OpmLog::warning("The pressure dependent TL values in "
                        "TLPMIXPA is missing or defaulted,"
                        "using dummy values");

        // default
        const std::vector<double> x = {0.0,1.0e20};
        const std::vector<double> y = {1.0,1.0};
        const TabulatedFunction ones = TabulatedFunction(2, x, y);
        for (unsigned regionIdx = 0; regionIdx < numMiscRegions; ++regionIdx) {
            tlPMixTable_[regionIdx] = ones;
        }
    }
}

#define INSTANTIATE_TYPE(T)                                                                             \
    template struct BlackOilSolventParams<T>;                                                           \
    template void BlackOilSolventParams<T>::initFromState<false>(const EclipseState&, const Schedule&); \
    template void BlackOilSolventParams<T>::initFromState<true>(const EclipseState&, const Schedule&);

INSTANTIATE_TYPE(double)

#if FLOW_INSTANTIATE_FLOAT
INSTANTIATE_TYPE(float)
#endif

} // namespace Opm
