// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 Ibrahim Alobaidan, Imperial College London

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
#pragma once

// Reads the SPHYST keyword (Spiteri et al. 2005 trapping and relative
// permeability hysteresis, krHysteresisModel = 10) from the deck.

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Deck/DeckView.hpp>
#include <opm/input/eclipse/Deck/DeckKeyword.hpp>
#include <opm/input/eclipse/Deck/DeckRecord.hpp>
#include <opm/input/eclipse/Deck/DeckItem.hpp>

struct SphystConfig {
    double alphaSP  = 0.0;
    double betaSP   = 0.0;
    double gammaSP  = 0.0;
    double shiftSP  = 0.0;
    double remobFac = 1.0;   // REMOB_FAC (1 = no remobilization)
    bool   present  = false;
};

inline SphystConfig readSphyst(const Opm::Deck& deck)
{
    SphystConfig cfg;

    // If the keyword is not present, just return defaults.
    if (!deck.hasKeyword("SPHYST"))
        return cfg;

    // Deck -> DeckView of the keyword
    const auto& kwView = deck["SPHYST"];   // DeckView<DeckKeyword>

    // First occurrence of SPHYST
    const auto& kw = kwView[0];            // DeckKeyword

    // First record of that keyword
    const auto& rec = kw.getRecord(0);     // DeckRecord

    // Items 0..4 correspond to AlphaSP, BetaSP, GammaSP, ShiftSP, REMOB_FAC.
    // In this OPM version, DeckItem exposes getSIDouble(0) for DOUBLE values.
    cfg.alphaSP  = rec.getItem(0).getSIDouble(0);  // 0 <= AlphaSP <= 1
    cfg.betaSP   = rec.getItem(1).getSIDouble(0);  // BetaSP >= 0
    cfg.gammaSP  = rec.getItem(2).getSIDouble(0);  // -2 <= GammaSP <= 3
    cfg.shiftSP  = rec.getItem(3).getSIDouble(0);  // ShiftSP >= 0
    cfg.remobFac = rec.getItem(4).getSIDouble(0);  // REMOB_FAC > 0, typically 1-2

    cfg.present = true;
    return cfg;
}
