/*
  Copyright 2020, NORCE AS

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

#include <flow/flow_blackoil.hpp>

#include <opm/models/blackoil/blackoilconvectivemixingmodule.hh>
#include <opm/models/blackoil/blackoildiffusionmodule.hh>

#include <opm/simulators/flow/DisabledTracerModel.hpp>
#include <opm/simulators/flow/Main.hpp>

namespace Opm::Properties {

template<class TypeTag>
struct Scalar<TypeTag, TTag::FlowProblemTPFA>
{
    using type = float;
};

// The tracer model needs the TpfaLinearizer
template<class TypeTag>
struct TracerModel<TypeTag, TTag::FlowProblemTPFA>
{
    using type = Opm::DisabledTracerModel<TypeTag>;
};

}

int main(int argc, char** argv)
{
    using TypeTag = Opm::Properties::TTag::FlowProblemTPFA;
    auto mainObject = Opm::Main(argc, argv);
    return mainObject.runStatic<TypeTag>();
}
