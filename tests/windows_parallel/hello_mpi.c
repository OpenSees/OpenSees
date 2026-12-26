/* MPI smoke test for the Windows parallel build (cmake/windows/build_win_mpi.py). */
#include <mpi.h>
#include <stdio.h>

int main(int argc, char **argv)
{
    int rank = -1, size = -1, len = 0, sum = 0;
    char name[MPI_MAX_PROCESSOR_NAME];
    char lib[MPI_MAX_LIBRARY_VERSION_STRING];

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Get_processor_name(name, &len);

    /* one collective so a broken transport shows up here, not later in MUMPS */
    MPI_Allreduce(&rank, &sum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

    if (rank == 0) {
        MPI_Get_library_version(lib, &len);
        printf("LIB %s\n", lib);
    }
    printf("HELLO rank %d of %d on %s allreduce %d\n", rank, size, name, sum);
    fflush(stdout);
    MPI_Finalize();
    return sum == size * (size - 1) / 2 ? 0 : 1;
}
