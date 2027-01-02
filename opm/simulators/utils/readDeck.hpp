/*
  Copyright 2013, 2014, 2015 SINTEF ICT, Applied Mathematics.
  Copyright 2014 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2015 IRIS AS
  Copyright 2014 STATOIL ASA.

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
#ifndef OPM_READDECK_HEADER_INCLUDED
#define OPM_READDECK_HEADER_INCLUDED

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <filesystem>
#include <memory>
#include <optional>
#include <string>

namespace Opm {
    class Deck;
    class EclipseState;
    class ErrorGuard;
    class ParseContext;
    class Python;
    class Schedule;
    class SummaryConfig;
    class UDQState;
    class WellTestState;
} // end namespace Opm

namespace Opm {

namespace Action {
class State;
}

enum class FileOutputMode {
    //! \brief No file output.
    OUTPUT_NONE = 0,

    //! \brief Output only to log files, no ECLIPSE output.
    OUTPUT_LOG_ONLY = 1,

    //! \brief Output to all files.
    OUTPUT_ALL = 3,
};

// Ensure that a directory exists, creating it if it does not.
void
ensureOutputDirExists(const std::string& cmdline_output_dir);

// Prepare the result ouptut directory by removing files from previous simulation runs.
void
prepareResultOutputDirectory(const std::string& baseName, const std::filesystem::path& outputDir);

std::unique_ptr<ParseContext> setupParseContext(const bool exitOnAllErrors);

// Ignore the unknown keywords in a ':'-separated list.
void ignoreKeywords(ParseContext& parseContext, const std::string& keywords);

// Setup the OpmLog backends for screen output
void setupStreamLogging(const std::string& stdout_log_id);

// Setup the OpmLog backends
FileOutputMode
setupLogging(Parallel::Communication& comm,
             const std::string&       deck_filename,
             const std::string&       cmdline_output_dir,
             const std::string&       cmdline_output,
             bool                     output_cout_,
             const std::string&       stdout_log_id,
             const bool               allRanksDbgLog);

/// \brief Reads the deck and creates all necessary objects if needed
///
/// If pointers already contains objects then they are used otherwise they
/// are created and can be used outside later.
///
/// Unless \p scheduleOnAllRanks, the ranks other than 0 get a partial
/// schedule (see ScheduleDistributor), except in reservoir coupling runs.
void readDeck(Parallel::Communication         comm,
              const std::string&              deckFilename,
              std::shared_ptr<EclipseState>&  eclipseState,
              std::shared_ptr<Schedule>&      schedule,
              std::unique_ptr<UDQState>&      udqState,
              std::unique_ptr<Action::State>& actionState,
              std::unique_ptr<WellTestState>& wtestState,
              std::shared_ptr<SummaryConfig>& summaryConfig,
              std::shared_ptr<Python>         python,
              const std::string&              parsingStrictness,
              const std::string&              actionParsingStrictness,
              const std::string&              inputSkipMode,
              const std::string&              ignoredKeywords,
              bool                            initFromRestart,
              bool                            checkDeck,
              bool                            keepKeywords,
              const std::optional<int>&       outputInterval,
              bool                            slaveMode,
              bool                            scheduleOnAllRanks = true);

/// \brief Stops with an error when a reservoir coupling run is restarted.
///
/// A run is a coupled one when it is a slave (\p slaveMode), or when its
/// deck has the SLAVES, GRUPMAST or GRUPSLAV keyword.  Restart of such a run is not
/// supported yet.  Called only for a deck that requests a restart.
///
/// \throw std::logic_error for a coupled run.
void checkReservoirCouplingRestart(const Deck& deck, bool slaveMode);

/// \brief Stops with an error for reservoir coupling input that the
/// simulator cannot run yet.
///
/// SLAVES, GRUPMAST and GRUPSLAV must be given before the first report
/// step, and SLAVES needs a build with MPI.
///
/// \throw std::logic_error when one of these rules is broken.
void checkReservoirCouplingSchedule(const Schedule& schedule);

/// \brief Stops with an error when a reservoir coupling run asks for a run
/// option that the coupling does not support yet.
///
/// The coupling is set up in the adaptive time stepping, so it needs
/// \p adaptiveTimeStepping.  Loading a saved simulator state
/// (\p loadSavedState, from --load-step) is not supported yet.  Nothing is
/// checked for a run that is not coupled.
///
/// \param coupled true for a reservoir coupling master or slave.
/// \param adaptiveTimeStepping True if adaptive time stepping is enabled
/// \param loadSavedState True to load a saved simulator state
/// \throw std::runtime_error when one of these rules is broken.
void checkReservoirCouplingRunOptions(bool coupled,
                                      bool adaptiveTimeStepping,
                                      bool loadSavedState);

void verifyValidCellGeometry(Parallel::Communication comm,
                             const EclipseState&     eclipseState);
} // end namespace Opm

#endif // OPM_READDECK_HEADER_INCLUDED
