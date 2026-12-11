#pragma once

#include "lapack.h"
#include "precision.h"
#include <cstddef>

#if defined(_MSC_VER)
    #define RESTRICT __restrict
#elif defined(__GNUC__) || defined(__clang__)
    #define RESTRICT __restrict__
#else
    #define RESTRICT
#endif

void computeFirstQR(double *Ahat, lapack_int sizeI, lapack_int sizeJ, double *R,
                    lapack_int ldR, double *tau, double *work, lapack_int lwork,
                    lapack_int &info);

void applyFirstQt(double *Ahat, lapack_int sizeI, lapack_int sizeJ, double *tau,
                  double *a0k, double *work, lapack_int lwork, lapack_int &info);

void applyR(lapack_int sizeJ, double *R, lapack_int ldR, double *mHat, lapack_int &info);

void applyQt(iReg tStart, iReg tEnd, const lapack_int* RESTRICT sizeJ,
             const lapack_int* RESTRICT sizeI, const std::size_t *qStart,
             double *Ahat, double *tau, double *a0k,
             lapack_int ncolsRHS, iReg ldc, double *work, lapack_int lwork,
             lapack_int &info);

void computeNewQR(iReg t, const lapack_int *sizeI, const lapack_int *sizeJ, std::size_t *qStart,
                  double *Ahat, double *tau, double *R, lapack_int ldR, double *work,
                  lapack_int lwork, lapack_int &info);
