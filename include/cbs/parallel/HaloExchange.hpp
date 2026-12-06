#pragma once

#include "cbs/core/Array.hpp"
#include "cbs/parallel/PartitionMetadata.hpp"

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

namespace cbs
{
    class HaloExchange
    {
    public:
#ifdef CBS3D_USE_MPI
        static void broadcastOwnedToGhosts(
            Array1D<Real>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator = MPI_COMM_WORLD);

        // COPIES INTEGER OWNER VALUES TO ALL LOCAL GHOST COPIES.
        static void broadcastOwnedToGhosts(
            Array1D<Int>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator = MPI_COMM_WORLD);

        static void broadcastOwnedToGhosts(
            Array2D<Real>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator = MPI_COMM_WORLD);

        static void sumGhostContributionsToOwners(
            Array1D<Real>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator = MPI_COMM_WORLD);

        // COMBINES GHOST MATERIAL-MASK BITS ON THE OWNING NODE.
        // REDUCES A NODAL QUANTITY TO ITS MINIMUM OVER EVERY RANK THAT HOLDS A
        // COPY OF THE NODE, LEAVING THE RESULT ON THE OWNER.
        //
        // NEEDED FOR LOCAL TIME STEPPING.  A NODE ON A PARTITION INTERFACE IS
        // SURROUNDED BY ELEMENTS ON BOTH SIDES OF THE CUT, AND EACH RANK CAN
        // ONLY SEE ITS OWN, SO EACH rank's CANDIDATE TIMESTEP FOR THAT NODE IS
        // THE MINIMUM OVER A SUBSET AND IS THEREFORE TOO LARGE.  WITHOUT THIS
        // REDUCTION TWO RANKS WOULD ADVANCE THE SAME NODE WITH DIFFERENT dt,
        // WHICH MAKES THE ASSEMBLED PRESSURE OPERATOR RANK-DEPENDENT.
        //
        // FOLLOW WITH broadcastOwnedToGhosts TO PUBLISH THE REDUCED VALUE BACK
        // TO THE GHOST COPIES.
        static void minGhostContributionsToOwners(
            Array1D<Real>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator);

        static void orGhostMasksToOwners(
            Array1D<Int>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator = MPI_COMM_WORLD);

        static void sumGhostContributionsToOwners(
            Array2D<Real>& values,
            const PartitionMetadata& metadata,
            MPI_Comm communicator = MPI_COMM_WORLD);
#endif
    };
}
