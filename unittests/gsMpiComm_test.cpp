/** @file gsMpiComm_test.cpp

    @brief Tests the serial communicator (rank, size, alltoall,
    alltoallv) and, when compiled with MPI, the registration of 64-bit
    integers with MPI.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
**/

#include "gismo_unittest.h"

SUITE(gsMpiComm_test)
{
    // A communicator built from the serial one is the single-process
    // communicator: rank 0 of 1. The expected values are the definition of
    // a one-process communicator, not output of the code. The serial
    // communicator is a named object: gsMpiComm comm(gsSerialComm()) would
    // declare a function instead of a communicator.
    TEST(serial_comm_rank_and_size)
    {
        gsMpi::init();
        gsSerialComm ser;
        gsMpiComm comm(ser);
        CHECK_EQUAL(0, comm.rank());
        CHECK_EQUAL(1, comm.size());
    }

    // alltoallv on one task copies the block send[sd..sd+sc) to
    // recv[rd..rd+rc) and writes nothing else. The reference is that
    // definition: the -7 sentinels must survive outside the target block and
    // the block must be the source elements 12, 13, 14 (send[i] = 10 + i).
    TEST(serial_alltoallv_honours_displacements)
    {
        index_t send[8] = {10, 11, 12, 13, 14, 15, 16, 17};
        index_t recv[12];
        std::fill(recv, recv + 12, -7);
        int sc = 3, sd = 2, rc = 3, rd = 5;
        CHECK_EQUAL(0, gsSerialComm::alltoallv(send, &sc, &sd, recv, &rc, &rd));
        for (index_t i = 0; i < 12; ++i)
        {
            if (i >= 5 && i < 8)
                CHECK_EQUAL(12 + (i - 5), recv[i]);
            else
                CHECK_EQUAL(-7, recv[i]);
        }

        // Through an instance, with a 64-bit element type: the copied block
        // is lsend[2..4] = 12, 13, 14.
        long long lsend[8] = {1LL << 40, 11, 12, 13, 14, 15, 16, -17};
        long long lrecv[12];
        std::fill(lrecv, lrecv + 12, -7LL);
        gsSerialComm ser;
        CHECK_EQUAL(0, ser.alltoallv(lsend, &sc, &sd, lrecv, &rc, &rd));
        for (index_t i = 0; i < 12; ++i)
        {
            if (i >= 5 && i < 8)
                CHECK_EQUAL(lsend[2 + (i - 5)], lrecv[i]);
            else
                CHECK_EQUAL(-7LL, lrecv[i]);
        }

        // Empty block: nothing is written, so every sentinel survives.
        index_t zrecv[12];
        std::fill(zrecv, zrecv + 12, -7);
        int zero = 0;
        CHECK_EQUAL(0, gsSerialComm::alltoallv(send, &zero, &sd, zrecv, &zero, &rd));
        for (index_t i = 0; i < 12; ++i)
            CHECK_EQUAL(-7, zrecv[i]);

        // A size-1 communicator behaves like the serial one: same result
        // as the static call above.
        gsMpi::init();
        gsMpiComm comm(gsMpi::localComm());
        CHECK_EQUAL(1, comm.size());
        index_t crecv[12];
        std::fill(crecv, crecv + 12, -7);
        CHECK_EQUAL(0, comm.alltoallv(send, &sc, &sd, crecv, &rc, &rd));
        CHECK(std::equal(recv, recv + 12, crecv));
    }

    // alltoall on one task copies the first sendcount elements of send to
    // recv and writes nothing else: recv[0..3] must be 1..4 (send[i] = i+1)
    // and recv[4..7] keep the -7 sentinel.
    TEST(serial_alltoall_copies_self_block)
    {
        index_t send[6] = {1, 2, 3, 4, 5, 6};
        index_t recv[8];
        std::fill(recv, recv + 8, -7);
        CHECK_EQUAL(0, gsSerialComm::alltoall(send, recv, 4, 4));
        for (index_t i = 0; i < 8; ++i)
            CHECK_EQUAL(i < 4 ? i + 1 : -7, recv[i]);

        // A size-1 communicator gives the same result as the serial one.
        gsMpi::init();
        gsMpiComm comm(gsMpi::localComm());
        CHECK_EQUAL(1, comm.size());
        index_t crecv[8];
        std::fill(crecv, crecv + 8, -7);
        CHECK_EQUAL(0, comm.alltoall(send, crecv, 4, 4));
        CHECK(std::equal(recv, recv + 8, crecv));
    }

#ifdef GISMO_WITH_MPI
    // 64-bit integer registration with MPI

    // The MPI datatype and reduction operation registered for (unsigned)
    // long long must be the native MPI ones: MPI_LONG_LONG,
    // MPI_UNSIGNED_LONG_LONG and MPI_SUM/PROD/MIN/MAX, as defined by the
    // MPI standard.
    TEST(long_long_native_mpi_registration)
    {
        gsMpi::init();
        CHECK(MPITraits<long long>::getType() == MPI_LONG_LONG);
        CHECK(MPITraits<unsigned long long>::getType() == MPI_UNSIGNED_LONG_LONG);

        CHECK((Generic_MPI_Op<long long, std::plus<long long> >::get() == MPI_SUM));
        CHECK((Generic_MPI_Op<long long, std::multiplies<long long> >::get() == MPI_PROD));
        CHECK((Generic_MPI_Op<long long, _mpi_Min<long long> >::get() == MPI_MIN));
        CHECK((Generic_MPI_Op<long long, _mpi_Max<long long> >::get() == MPI_MAX));
        CHECK((Generic_MPI_Op<unsigned long long, std::plus<unsigned long long> >::get() == MPI_SUM));
        CHECK((Generic_MPI_Op<unsigned long long, std::multiplies<unsigned long long> >::get() == MPI_PROD));
        CHECK((Generic_MPI_Op<unsigned long long, _mpi_Min<unsigned long long> >::get() == MPI_MIN));
        CHECK((Generic_MPI_Op<unsigned long long, _mpi_Max<unsigned long long> >::get() == MPI_MAX));
    }

    // On a communicator of size one, the sum, minimum and maximum of any
    // data are the data themselves, so each in-place reduction must return 0
    // and leave the buffer equal to the reference values. The values exceed
    // 32 bits (2^40, 2^63, 2^50): this checks that sum, min and max run for
    // long long, unsigned long long and int64_t; the registered MPI datatypes
    // and operations are checked by long_long_native_mpi_registration.
    TEST(long_long_reductions_on_size_one_comm)
    {
        gsMpi::init();
        gsMpiComm comm(gsMpi::localComm());
        CHECK_EQUAL(1, comm.size());

        const long long ll[3] = {1, 1LL << 40, -5};
        long long llbuf[3];
        std::copy(ll, ll + 3, llbuf);
        CHECK_EQUAL(0, comm.sum(llbuf, 3));
        CHECK(std::equal(ll, ll + 3, llbuf));
        CHECK_EQUAL(0, comm.min(llbuf, 3));
        CHECK(std::equal(ll, ll + 3, llbuf));
        CHECK_EQUAL(0, comm.max(llbuf, 3));
        CHECK(std::equal(ll, ll + 3, llbuf));

        const unsigned long long ull[3] = {0, 1ULL << 63, 7};
        unsigned long long ullbuf[3];
        std::copy(ull, ull + 3, ullbuf);
        CHECK_EQUAL(0, comm.sum(ullbuf, 3));
        CHECK(std::equal(ull, ull + 3, ullbuf));
        CHECK_EQUAL(0, comm.min(ullbuf, 3));
        CHECK(std::equal(ull, ull + 3, ullbuf));
        CHECK_EQUAL(0, comm.max(ullbuf, 3));
        CHECK(std::equal(ull, ull + 3, ullbuf));

        const int64_t i64[3] = {-1, 1LL << 50, 3};
        int64_t i64buf[3];
        std::copy(i64, i64 + 3, i64buf);
        CHECK_EQUAL(0, comm.sum(i64buf, 3));
        CHECK(std::equal(i64, i64 + 3, i64buf));
        CHECK_EQUAL(0, comm.min(i64buf, 3));
        CHECK(std::equal(i64, i64 + 3, i64buf));
        CHECK_EQUAL(0, comm.max(i64buf, 3));
        CHECK(std::equal(i64, i64 + 3, i64buf));
    }
#endif

} // SUITE(gsMpiComm_test)
