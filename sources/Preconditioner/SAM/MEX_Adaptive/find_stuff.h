#pragma once

#ifdef I
#undef I
#endif

#include "precision.h"

#if defined(_MSC_VER)
    #define RESTRICT __restrict
#elif defined(__GNUC__) || defined(__clang__)
    #define RESTRICT __restrict__
#else
    #define RESTRICT
#endif

double fullA0k(const std::size_t * RESTRICT iat0,
               const std::size_t * RESTRICT ja0, const double * RESTRICT coef0,
               const iReg k, double * RESTRICT A0k,
               iReg * RESTRICT A0k_idx, iReg &A0k_nnz);

void findNonZeroInColJ(const iReg *RESTRICT J, const std::size_t *RESTRICT iatk,
                       const std::size_t *RESTRICT jak, const iReg n2old, const iReg n2,
                       iReg *RESTRICT I, iReg &sizeI,
                       iReg *RESTRICT visited, const iReg tag);

void getA0k(double *a0k, const iReg *I, iReg sizeI, iReg oldSizeI, const double* fullA0k);

void getAhat_direct(const iReg * RESTRICT posInI, iReg sizeI,
                    const iReg * RESTRICT J, iReg Jstart, iReg Jend,
                    const std::size_t * RESTRICT iatkT, const std::size_t * RESTRICT jakT,
                    const double * RESTRICT coefkT, double * RESTRICT Ahat,
                    std::size_t &Astart);

void getAJ(const iReg *J, iReg Jstart, iReg Jend, const std::size_t *jatk,
           const std::size_t *iak, const double *coefk,
           const std::size_t **iaAJ, const double **coefAJ, std::size_t *jatAJ);

void findJtilde(iReg *Jtilde, iReg &JtildeSize,
                const iReg* RESTRICT L, const iReg sizeL,
                const std::size_t* RESTRICT iatk, const std::size_t* RESTRICT jak,
                const iReg* RESTRICT J, const iReg sizeJ,
                uint8_t* RESTRICT seen);
