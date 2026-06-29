#ifndef RK4_H
#define RK4_H

#include <cstddef>
#include "DataStructs.h"
#include "RHSoperator.h"

template <class T>
struct RK4Workspace {
    DataStruct<T> k1;
    DataStruct<T> k2;
    DataStruct<T> k3;
    DataStruct<T> k4;
    DataStruct<T> tmp;

    explicit RK4Workspace(std::size_t n = 0) : k1(n), k2(n), k3(n), k4(n), tmp(n) {}

    void resize(std::size_t n) {
        if (k1.getSize() != n) {
            k1.setSize(n);
            k2.setSize(n);
            k3.setSize(n);
            k4.setSize(n);
            tmp.setSize(n);
        }
    }
};

template <class T>
void rk4Step(DataStruct<T>& U, T dt, const Central1D<T>& rhsOperator, RK4Workspace<T>& ws) {
    const std::size_t n = U.getSize();
    ws.resize(n);

    rhsOperator.evalRHS(U, ws.k1);

    for (std::size_t i = 0; i < n; ++i) ws.tmp[i] = U[i] + T{0.5} * dt * ws.k1[i];
    rhsOperator.evalRHS(ws.tmp, ws.k2);

    for (std::size_t i = 0; i < n; ++i) ws.tmp[i] = U[i] + T{0.5} * dt * ws.k2[i];
    rhsOperator.evalRHS(ws.tmp, ws.k3);

    for (std::size_t i = 0; i < n; ++i) ws.tmp[i] = U[i] + dt * ws.k3[i];
    rhsOperator.evalRHS(ws.tmp, ws.k4);

    for (std::size_t i = 0; i < n; ++i) {
        U[i] += (dt / T{6}) * (ws.k1[i] + T{2} * ws.k2[i] + T{2} * ws.k3[i] + ws.k4[i]);
    }
}

#endif // RK4_H
