/*
  Copyright 2026 Equinor ASA.
  Created by Artur Castiel.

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

#ifndef OPM_WELL_SOLVE_DAMPING_HEADER_INCLUDED
#define OPM_WELL_SOLVE_DAMPING_HEADER_INCLUDED

#include <algorithm>

namespace Opm {

/// Damping of the inner solve of a well under THP control.
///
/// A producer under THP control flows where its inflow meets its lift curve.
/// There can be two such rates. The well can only stay at the higher one: near
/// the lower one, a small change of the rate grows by itself. Newton's method
/// does not know this. It can end at the lower rate, or jump between open and
/// stopped.
///
/// The damping adds the term (Q - Q of this iterate) / delta to the mass
/// balances of the well, where Q is its surface rate. The iterations then
/// follow the rate as it would change in time, away from the lower rate and
/// towards the higher one. The term is zero at every iterate. So the residual
/// and the solutions of the well equations stay the same, and only the Newton
/// matrix changes.
///
/// This class holds the state of the damping during one inner solve, and the
/// rule for delta: it grows as the residual falls, so the last iterations are
/// those of Newton's method. The rule is pseudo-transient continuation with
/// switched evolution relaxation, see C. T. Kelley and D. E. Keyes, SIAM J.
/// Numer. Anal. 35 (1998) 508-523. The numbers 0.1, 10 and 0.5 below are not
/// from there, they were found with test models.
///
/// \tparam Scalar Type of the residual norm and of delta.
template<class Scalar>
class WellSolveDamping
{
public:
    /// First and smallest delta. A smaller value avoids the lower rate more often, but needs more iterations.
    static constexpr Scalar min_delta = 0.1;

    /// Largest delta. The term is negligible long before, the bound only keeps delta finite.
    static constexpr Scalar max_delta = 1.0e10;

    /// Damped iterations without a test of the residual. It can rise at first, while the rate leaves the lower crossing.
    static constexpr int num_free_iterations = 10;

    /// Part of the first residual norm that may be left after these iterations. More means that the damping does not help.
    static constexpr Scalar max_residual_left = 0.5;

    /// Sets a flag of the damping while the object exists, also if the solve ends with an exception.
    class FlagScope
    {
    public:
        /// \brief Sets the flag.
        /// \param flag The flag.
        /// \param value Value of the flag while the object exists.
        FlagScope(bool& flag, const bool value)
            : flag_(flag), value_before_(flag)
        {
            flag_ = value;
        }

        /// \brief Gives the flag its old value.
        ~FlagScope()
        {
            flag_ = value_before_;
        }

        FlagScope(const FlagScope&) = delete;
        FlagScope& operator=(const FlagScope&) = delete;

    private:
        bool& flag_;        //!< The flag
        bool value_before_; //!< Value of the flag before this object
    };

    /// \brief Starts an inner solve.
    /// \param enable Whether the damping may be used in this solve.
    /// \return Object that has to exist during the solve. The damping is off when it is gone.
    [[nodiscard]] FlagScope startSolve(const bool enable)
    {
        this->restart();
        num_iterations_ = 0;
        return FlagScope(active_, enable && allowed_ && !suspended_);
    }

    /// \brief Allows the damping, because a failed solve will be repeated without it.
    /// \return Object that has to exist during the solves. The damping is not allowed without it.
    [[nodiscard]] FlagScope allow()
    {
        return FlagScope(allowed_, true);
    }

    /// \brief Switches the damping off for all inner solves, also if they ask for it.
    /// \return Object that has to exist during these solves.
    [[nodiscard]] FlagScope suspend()
    {
        return FlagScope(suspended_, true);
    }

    /// \brief Starts again with the smallest delta, after a change of control or status of the well.
    ///
    /// The iterations are still counted from the start of the solve.
    void restart()
    {
        delta_ = 0.0;
    }

    /// \brief Whether the damping is on.
    /// \return True in an inner solve that uses the damping, until the term is left out.
    bool active() const
    {
        return active_;
    }

    /// \brief Whether the term was in the Newton matrix since the last call of resetUsed().
    /// \return True if at least one iteration was damped.
    bool used() const
    {
        return used_;
    }

    /// \brief Whether a failed solve has to be repeated without damping.
    /// \return True if the solve was damped, and may be repeated.
    bool repeatUndamped() const
    {
        return used_ && allowed_ && !suspended_;
    }

    /// \brief Forgets the damped iterations of earlier solves.
    void resetUsed()
    {
        used_ = false;
    }

    /// \brief Updates delta for the current iterate.
    ///
    /// The term is left out for the rest of the solve if the damped iterations
    /// do not reduce the residual enough, or if it cannot help at this iterate.
    ///
    /// \param residual_norm Norm of the residual of the mass balances at this iterate.
    /// \param cannot_help Function without arguments that tells whether the term cannot help at this iterate.
    /// \return The factor 1 / delta of the term, or zero if the term is left out.
    template<class CannotHelp>
    Scalar inverseDelta(const Scalar residual_norm, const CannotHelp& cannot_help)
    {
        if (delta_ <= 0.0) {
            delta_ = min_delta;
        } else {
            delta_ = residual_norm > 0.0
                ? std::min(std::max(delta_ * last_norm_ / residual_norm, min_delta), max_delta)
                : max_delta;
        }
        last_norm_ = residual_norm;

        if (num_iterations_++ == 0) {
            first_norm_ = residual_norm;
        }
        const bool no_progress = num_iterations_ > num_free_iterations
            && residual_norm > max_residual_left * first_norm_;

        if (no_progress || cannot_help()) {
            active_ = false;
            return 0.0;
        }
        used_ = true;
        return 1.0 / delta_;
    }

private:
    bool active_{false};     //!< Whether the term is in the Newton matrix of the inner solve
    bool allowed_{false};    //!< Whether a failed solve will be repeated without damping
    bool suspended_{false};  //!< Whether the damping is off for all inner solves
    bool used_{false};       //!< Whether an iteration was damped since the last reset
    Scalar delta_{0.0};      //!< Delta of the last iterate, zero before the first one
    Scalar last_norm_{0.0};  //!< Residual norm of the last iterate
    Scalar first_norm_{0.0}; //!< Residual norm of the first damped iterate of the solve
    int num_iterations_{0};  //!< Number of damped iterates in the solve
};

} // namespace Opm

#endif // OPM_WELL_SOLVE_DAMPING_HEADER_INCLUDED
