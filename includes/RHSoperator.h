#ifndef RHSOPERATOR_H
#define RHSOPERATOR_H

#include <mpi.h>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include "DataStructs.h"
#include "FluxFunctions.h"

template <class T>
struct GhostElements {
    T left{};   // ultimo valor del vecino izquierdo
    T right{};  // primer valor del vecino derecho
};

template <class T>
class Central1D {
public:
    Central1D(T dx, const LinearFlux<T>& flux, MPI_Comm comm = MPI_COMM_WORLD)
        : dx_(dx), flux_(flux), comm_(comm) {
        MPI_Comm_rank(comm_, &rank_);
        MPI_Comm_size(comm_, &worldSize_);
        leftRank_  = (rank_ - 1 + worldSize_) % worldSize_;
        rightRank_ = (rank_ + 1) % worldSize_;
    }

    GhostElements<T> exchangeGhosts(const DataStruct<T>& Uin) const {
        if (Uin.getSize() == 0) {
            throw std::runtime_error("A process owns zero points. Use numPoints >= worldSize.");
        }

        GhostElements<T> ghost{};
        const T sendLeft = Uin[0];
        const T sendRight = Uin[Uin.getSize() - 1];

        // Envio mi primer valor al vecino izquierdo y recibo del vecino derecho
        // su primer valor. Ese valor es el ghost derecho de mi subdominio.
        MPI_Sendrecv(&sendLeft,   1, mpiType(), leftRank_,  101,
                     &ghost.right, 1, mpiType(), rightRank_, 101,
                     comm_, MPI_STATUS_IGNORE);

        // Envio mi ultimo valor al vecino derecho y recibo del vecino izquierdo
        // su ultimo valor. Ese valor es el ghost izquierdo de mi subdominio.
        MPI_Sendrecv(&sendRight, 1, mpiType(), rightRank_, 102,
                     &ghost.left, 1, mpiType(), leftRank_,  102,
                     comm_, MPI_STATUS_IGNORE);

        return ghost;
    }

    void evalRHS(const DataStruct<T>& Uin, DataStruct<T>& RHS) const {
        const std::size_t n = Uin.getSize();
        if (RHS.getSize() != n) RHS.setSize(n);

        const GhostElements<T> ghost = exchangeGhosts(Uin);
        for (std::size_t j = 0; j < n; ++j) {
            const T uL = (j == 0)     ? ghost.left  : Uin[j - 1];
            const T uR = (j == n - 1) ? ghost.right : Uin[j + 1];
            RHS[j] = -(flux_.computeFlux(uR) - flux_.computeFlux(uL)) / (T{2} * dx_);
        }
    }

private:
    MPI_Datatype mpiType() const {
        if constexpr (std::is_same_v<T, double>) {
            return MPI_DOUBLE;
        } else if constexpr (std::is_same_v<T, float>) {
            return MPI_FLOAT;
        } else {
            static_assert(std::is_same_v<T, double> || std::is_same_v<T, float>,
                          "Central1D only supports float or double MPI exchange.");
        }
    }

    T dx_{};
    const LinearFlux<T>& flux_;
    MPI_Comm comm_{};
    int rank_{};
    int worldSize_{};
    int leftRank_{};
    int rightRank_{};
};

#endif // RHSOPERATOR_H
