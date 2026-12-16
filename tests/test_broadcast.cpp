/*
  Copyright 2018 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2018 Equinor.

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

#define BOOST_TEST_MODULE TestBroadCast
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include <opm/input/eclipse/Schedule/SummaryState.hpp>

#include <opm/simulators/utils/MPIPacker.hpp>
#include <opm/simulators/utils/MPISerializer.hpp>
#include <dune/common/parallel/mpihelper.hh>

#include <cstddef>
#include <exception>
#include <map>
#include <numeric>
#include <string>

#if HAVE_MPI
struct MPIError : public std::exception
{
    MPIError(std::string s, int e) : errorstring(std::move(s)), errorcode(e){}

    const char* what() const noexcept override
    { return errorstring.c_str(); }

    std::string errorstring;
    int errorcode;
};

void MPI_err_handler(MPI_Comm*, int* err_code, ...)
{
    std::vector<char> err_string(MPI_MAX_ERROR_STRING);
    int err_length;
    MPI_Error_string(*err_code, err_string.data(), &err_length);
    std::string s(err_string.data(), err_length);
    std::cerr << "An MPI Error ocurred:" << std::endl << s << std::endl;
    throw MPIError(s, *err_code);
}
#endif

bool
init_unit_test_func()
{
    return true;
}

BOOST_AUTO_TEST_CASE(BroadCast)
{
    const auto& cc = Dune::MPIHelper::getCommunication();

    std::vector<double> d(3);
    if (cc.rank() == 1)
        std::iota(d.begin(), d.end(), 1.0);

    std::vector<int> i(3);
    if (cc.rank() == 1)
        std::iota(i.begin(), i.end(), 4);

    double d1 = cc.rank() == 1 ? 7.0 : 0.0;
    size_t i1 = cc.rank() == 1 ? 8 : 0;

    Opm::Parallel::MpiSerializer ser(cc);
    ser.broadcast(Opm::Parallel::RootRank{1}, d, i, d1, i1);

    for (size_t c = 0; c < 3; ++c) {
        BOOST_CHECK_EQUAL(d[c], 1.0+c);
        BOOST_CHECK_EQUAL(i[c], 4+c);
    }
    BOOST_CHECK_EQUAL(d1, 7.0);
    BOOST_CHECK_EQUAL(i1, 8);
}

BOOST_AUTO_TEST_CASE(BroadcastMap)
{
    const auto& cc = Dune::MPIHelper::getCommunication();

    std::map<std::string, std::string> values;
    if (cc.rank() == 1) {
        values.emplace("first", "one");
        values.emplace("second", "two");
    }

    Opm::Parallel::MpiSerializer ser(cc);
    ser.broadcast(Opm::Parallel::RootRank{1}, values);

    BOOST_CHECK_EQUAL(values.size(), 2);
    BOOST_CHECK_EQUAL(values.at("first"), "one");
    BOOST_CHECK_EQUAL(values.at("second"), "two");
}

namespace {

// The summary state the root sends in a given round.
Opm::SummaryState rootSummaryState(const int round)
{
    Opm::SummaryState st;
    st.update_elapsed(86400.0 * (round + 1));
    st.update("FOPR", 100.0 + round);
    st.update_well_var("P1", "WOPR", 10.0 + round);
    st.update_group_var("G1", "GOPR", 20.0 + round);
    for (std::size_t conn = 1; conn <= 3; ++conn) {
        st.update_conn_var("P1", "COPR", conn, round + 0.1 * conn);
    }
    for (std::size_t seg = 1; seg <= 4; ++seg) {
        st.update_segment_var("P1", "SOFR", seg, 2.0 * round + seg);
        st.update_segment_var("P1", "SPR", seg, 200.0 - seg - round);
    }
    if (round > 0) {
        st.update_conn_var("P2", "CWPR", 7, 3.0 * round);
    }
    return st;
}

// A receiver's summary state before the broadcasts.
Opm::SummaryState receiverSummaryState(const int rank)
{
    Opm::SummaryState st;
    st.update("FOPR", -1.0);
    st.update_conn_var("P1", "COPR", 9, -2.0);
    st.update_conn_var("P3", "CGPR", 1, rank);
    st.update_segment_var("P3", "SGFR", 2, rank + 0.5);
    st.update_well_var("P3", "WGPR", rank);
    return st;
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(MemBcastAppendSummaryState)
{
    const auto& cc = Dune::MPIHelper::getCommunication();
    const int root = cc.size() - 1;
    const bool isRoot = cc.rank() == root;

    // The memcpy serializer must give what the MPI_Pack serializer gives.
    auto mem = isRoot ? rootSummaryState(0) : receiverSummaryState(cc.rank());
    auto mpi = mem;

    for (int round = 0; round < 3; ++round) {
        if (isRoot) {
            mem = rootSummaryState(round);
            mpi = mem;
        }
        const auto before = mem;

        Opm::Parallel::MemBcastSerializer{cc}.append(mem, root);
        Opm::Parallel::MpiSerializer{cc}.append(mpi, root);

        BOOST_CHECK(mem == mpi);
        if (isRoot) {
            BOOST_CHECK(mem == before);
            continue;
        }

        const auto sent = rootSummaryState(round);
        BOOST_CHECK_EQUAL(mem.get_elapsed(), sent.get_elapsed());
        BOOST_CHECK_EQUAL(mem.get("FOPR"), sent.get("FOPR"));
        BOOST_CHECK_EQUAL(mem.get_well_var("P1", "WOPR"), sent.get_well_var("P1", "WOPR"));
        BOOST_CHECK_EQUAL(mem.get_group_var("G1", "GOPR"), sent.get_group_var("G1", "GOPR"));
        for (std::size_t conn = 1; conn <= 3; ++conn) {
            BOOST_CHECK_EQUAL(mem.get_conn_var("P1", "COPR", conn),
                              sent.get_conn_var("P1", "COPR", conn));
        }
        for (std::size_t seg = 1; seg <= 4; ++seg) {
            BOOST_CHECK_EQUAL(mem.get_segment_var("P1", "SOFR", seg),
                              sent.get_segment_var("P1", "SOFR", seg));
            BOOST_CHECK_EQUAL(mem.get_segment_var("P1", "SPR", seg),
                              sent.get_segment_var("P1", "SPR", seg));
        }
        BOOST_CHECK_EQUAL(mem.has_conn_var("P2", "CWPR", 7), round > 0);
        if (round > 0) {
            BOOST_CHECK_EQUAL(mem.get_conn_var("P2", "CWPR", 7), 3.0 * round);
        }

        // A sent variable replaces all the receiver's values of it.
        BOOST_CHECK(!mem.has_conn_var("P1", "COPR", 9));

        // Variables the root does not send are kept.
        BOOST_CHECK_EQUAL(mem.get_conn_var("P3", "CGPR", 1), cc.rank());
        BOOST_CHECK_EQUAL(mem.get_segment_var("P3", "SGFR", 2), cc.rank() + 0.5);
        BOOST_CHECK_EQUAL(mem.get_well_var("P3", "WGPR"), cc.rank());
    }
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);
#if HAVE_MPI
    // register a throwing error handler to allow for
    // debugging with "catch throw" in gdb
    MPI_Errhandler handler;
    MPI_Comm_create_errhandler(MPI_err_handler, &handler);
    MPI_Comm_set_errhandler(MPI_COMM_WORLD, handler);
#endif
    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
