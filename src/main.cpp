#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "DataStructs.h"
#include "FluxFunctions.h"
#include "RHSoperator.h"
#include "rk4.h"

using Float = double;

struct Options {
    int numPoints = 100000;
    int numSteps = -1;          // Si es >0, se ejecuta un numero fijo de pasos.
    Float waveNumber = 2.0;
    Float tFinal = 1.0;
    Float cfl = 2.4;
    Float speed = 1.0;
    bool writeOutput = false;
    std::string outputDir = "results";
};

static void printUsage(int rank) {
    if (rank != 0) return;
    std::cout << "Usage: ./wave_mpi [--points N] [--steps Nsteps] [--k K] [--tf T] "
              << "[--cfl CFL] [--speed A] [--write-output 0|1] [--output-dir DIR]\n\n"
              << "If --steps is provided, the code runs exactly that number of RK4 steps "
              << "with dt = CFL*dx/|speed|. Otherwise it advances until --tf.\n";
}

static Options parseArgs(int argc, char** argv, int rank) {
    Options opt;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto requireValue = [&](const std::string& name) {
            if (i + 1 >= argc) {
                if (rank == 0) std::cerr << "Missing value for " << name << "\n";
                MPI_Abort(MPI_COMM_WORLD, 2);
            }
        };

        if (arg == "--points") { requireValue(arg); opt.numPoints = std::stoi(argv[++i]); }
        else if (arg == "--steps") { requireValue(arg); opt.numSteps = std::stoi(argv[++i]); }
        else if (arg == "--k") { requireValue(arg); opt.waveNumber = std::stod(argv[++i]); }
        else if (arg == "--tf") { requireValue(arg); opt.tFinal = std::stod(argv[++i]); }
        else if (arg == "--cfl") { requireValue(arg); opt.cfl = std::stod(argv[++i]); }
        else if (arg == "--speed") { requireValue(arg); opt.speed = std::stod(argv[++i]); }
        else if (arg == "--write-output") { requireValue(arg); opt.writeOutput = (std::stoi(argv[++i]) != 0); }
        else if (arg == "--output-dir") { requireValue(arg); opt.outputDir = argv[++i]; }
        else if (arg == "--help" || arg == "-h") { printUsage(rank); MPI_Finalize(); std::exit(0); }
        else {
            if (rank == 0) std::cerr << "Unknown argument: " << arg << "\n";
            printUsage(rank);
            MPI_Abort(MPI_COMM_WORLD, 3);
        }
    }
    return opt;
}

static int localSizeForRank(int rank, int worldSize, int numPoints) {
    const int base = numPoints / worldSize;
    const int rest = numPoints % worldSize;
    // Tal como indica el enunciado, el resto se asigna al ultimo proceso.
    return base + ((rank == worldSize - 1) ? rest : 0);
}

static int globalStartForRank(int rank, int worldSize, int numPoints) {
    const int base = numPoints / worldSize;
    return rank * base;
}

static Float exactSolution(Float x, Float t, Float waveNumber, Float speed) {
    constexpr Float twoPi = 6.283185307179586476925286766559;
    Float shifted = x - speed * t;
    shifted -= std::floor(shifted); // periodic wrap to [0,1)
    return std::sin(waveNumber * twoPi * shifted);
}

static void writeGatheredCsv(const std::string& filename,
                             const std::vector<Float>& x,
                             const std::vector<Float>& u,
                             const std::vector<Float>& exact) {
    std::ofstream file(filename, std::ios::trunc);
    file << std::setprecision(16);
    file << "x,u_numeric,u_exact,error\n";
    for (std::size_t i = 0; i < x.size(); ++i) {
        file << x[i] << ',' << u[i] << ',' << exact[i] << ',' << (u[i] - exact[i]) << '\n';
    }
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank = 0;
    int worldSize = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &worldSize);

    const Options opt = parseArgs(argc, argv, rank);

    if (opt.numPoints < worldSize) {
        if (rank == 0) std::cerr << "numPoints must be >= number of MPI processes.\n";
        MPI_Abort(MPI_COMM_WORLD, 4);
    }
    if (opt.speed == 0.0) {
        if (rank == 0) std::cerr << "speed must be non-zero.\n";
        MPI_Abort(MPI_COMM_WORLD, 5);
    }
    if (opt.numSteps == 0 || opt.numSteps < -1) {
        if (rank == 0) std::cerr << "--steps must be positive when provided.\n";
        MPI_Abort(MPI_COMM_WORLD, 6);
    }

    const int localN = localSizeForRank(rank, worldSize, opt.numPoints);
    const int start = globalStartForRank(rank, worldSize, opt.numPoints);
    const Float dx = Float{1} / static_cast<Float>(opt.numPoints);
    const Float dtNominal = opt.cfl * dx / std::abs(opt.speed);

    DataStruct<Float> x(localN), u(localN), uInitial(localN);
    for (int i = 0; i < localN; ++i) {
        const int globalIndex = start + i;
        x[i] = static_cast<Float>(globalIndex) * dx;
        u[i] = exactSolution(x[i], 0.0, opt.waveNumber, opt.speed);
        uInitial[i] = u[i];
    }

    LinearFlux<Float> flux(opt.speed);
    Central1D<Float> rhs(dx, flux, MPI_COMM_WORLD);
    RK4Workspace<Float> rkWorkspace(static_cast<std::size_t>(localN));

    MPI_Barrier(MPI_COMM_WORLD);
    const double t0 = MPI_Wtime();

    Float time = 0.0;
    int stepsDone = 0;
    if (opt.numSteps > 0) {
        for (int step = 0; step < opt.numSteps; ++step) {
            rk4Step(u, dtNominal, rhs, rkWorkspace);
            time += dtNominal;
        }
        stepsDone = opt.numSteps;
    } else {
        while (time < opt.tFinal - Float{1e-15}) {
            const Float dt = std::min(dtNominal, opt.tFinal - time);
            rk4Step(u, dt, rhs, rkWorkspace);
            time += dt;
            ++stepsDone;
        }
    }

    MPI_Barrier(MPI_COMM_WORLD);
    const double elapsedLocal = MPI_Wtime() - t0;
    double elapsedMax = 0.0;
    MPI_Reduce(&elapsedLocal, &elapsedMax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    Float localError2 = 0.0;
    Float localMass0 = 0.0;
    Float localMass = 0.0;
    for (int i = 0; i < localN; ++i) {
        const Float ex = exactSolution(x[i], time, opt.waveNumber, opt.speed);
        const Float diff = u[i] - ex;
        localError2 += diff * diff;
        localMass0 += uInitial[i] * dx;
        localMass += u[i] * dx;
    }

    Float globalError2 = 0.0;
    Float globalMass0 = 0.0;
    Float globalMass = 0.0;
    MPI_Reduce(&localError2, &globalError2, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&localMass0, &globalMass0, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&localMass, &globalMass, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    if (opt.writeOutput) {
        std::vector<int> counts(worldSize), displs(worldSize);
        for (int r = 0; r < worldSize; ++r) {
            counts[r] = localSizeForRank(r, worldSize, opt.numPoints);
            displs[r] = globalStartForRank(r, worldSize, opt.numPoints);
        }

        std::vector<Float> xGlobal, uGlobal, exactGlobal;
        if (rank == 0) {
            std::filesystem::create_directories(opt.outputDir);
            xGlobal.resize(opt.numPoints);
            uGlobal.resize(opt.numPoints);
            exactGlobal.resize(opt.numPoints);
        }

        MPI_Gatherv(x.getData(), localN, MPI_DOUBLE,
                    rank == 0 ? xGlobal.data() : nullptr,
                    counts.data(), displs.data(), MPI_DOUBLE,
                    0, MPI_COMM_WORLD);

        MPI_Gatherv(u.getData(), localN, MPI_DOUBLE,
                    rank == 0 ? uGlobal.data() : nullptr,
                    counts.data(), displs.data(), MPI_DOUBLE,
                    0, MPI_COMM_WORLD);

        if (rank == 0) {
            for (int i = 0; i < opt.numPoints; ++i) {
                exactGlobal[i] = exactSolution(xGlobal[i], time, opt.waveNumber, opt.speed);
            }
            writeGatheredCsv(opt.outputDir + "/final_solution.csv", xGlobal, uGlobal, exactGlobal);
        }
    }

    if (rank == 0) {
        const Float l2Error = std::sqrt(globalError2 / static_cast<Float>(opt.numPoints));
        const Float massError = std::abs(globalMass - globalMass0);
        const int base = opt.numPoints / worldSize;
        const int rest = opt.numPoints % worldSize;

        std::cout << std::setprecision(12);
        std::cout << "processes,num_points,base_points,last_rank_extra,t_final,cfl,k,steps,dt,time_s,l2_error,mass_error\n";
        std::cout << worldSize << ',' << opt.numPoints << ',' << base << ',' << rest << ','
                  << time << ',' << opt.cfl << ',' << opt.waveNumber << ',' << stepsDone << ','
                  << dtNominal << ',' << elapsedMax << ',' << l2Error << ',' << massError << '\n';
    }

    MPI_Finalize();
    return 0;
}
