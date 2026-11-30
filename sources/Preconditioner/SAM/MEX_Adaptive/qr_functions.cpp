#include "qr_functions.h"
#include "blas.h"
#include "lapack.h"

void computeFirstQR(double *Ahat, lapack_int sizeI, lapack_int sizeJ, double *R,
                    lapack_int ldR, double *tau, double *work, lapack_int lwork,
                    lapack_int &info) {
    if (sizeJ == 1) {
        if (sizeI <= 1) {
            tau[0] = 0.0;
        } else {
            lapack_int one = 1;
            dlarfg(&sizeI, &Ahat[0], Ahat + 1, &one, &tau[0]);
        }
        R[0] = Ahat[0];
        info = 0;
        return;
    }

    dgeqrf(&sizeI, &sizeJ, Ahat, &sizeI, tau, work, &lwork, &info);
    if (info != 0) {
        return;
    }

    for (lapack_int j = 0; j < sizeJ; ++j) {
        for (lapack_int i = 0; i <= j; ++i) {
            R[i + j * ldR] = Ahat[i + j * sizeI];
        }
    }
}

void applyFirstQt(double *Ahat, lapack_int sizeI, lapack_int sizeJ, double *tau,
                  double *a0k, double *work, lapack_int lwork, lapack_int &info) {
    if (sizeJ == 1) {
        if (sizeI > 1) {
            char side = 'L';
            lapack_int one = 1;
            const double save_v0 = Ahat[0];
            Ahat[0] = 1.0;
#if defined(__clang__) && !defined(MATLAB_MEX_FILE)
            dlarf_(&side, &sizeI, &one, Ahat, &one, &tau[0], a0k, &sizeI, work, 1);
#else
            dlarf(&side, &sizeI, &one, Ahat, &one, &tau[0], a0k, &sizeI, work);
#endif
            Ahat[0] = save_v0;
        }
        info = 0;
        return;
    }

    char side = 'L';
    char trans = 'T';
    lapack_int one = 1;

#if defined(__clang__) && !defined(MATLAB_MEX_FILE)
    dormqr_(&side, &trans, &sizeI, &one, &sizeJ,
            Ahat, &sizeI, tau, a0k, &sizeI, work, &lwork, &info, 1, 1);
#else
    dormqr(&side, &trans, &sizeI, &one, &sizeJ,
           Ahat, &sizeI, tau, a0k, &sizeI, work, &lwork, &info);
#endif
}

void applyR(lapack_int sizeJ, double *R, lapack_int ldR, double *mHat, lapack_int &info) {
    char uplo = 'U';
    char trans = 'N';
    char diag = 'N';
    lapack_int nrhs = 1;

#if defined(__clang__) && !defined(MATLAB_MEX_FILE)
    dtrtrs_(&uplo, &trans, &diag, &sizeJ, &nrhs,
            R, &ldR, mHat, &sizeJ, &info, 1, 1, 1);
#else
    dtrtrs(&uplo, &trans, &diag, &sizeJ, &nrhs,
           R, &ldR, mHat, &sizeJ, &info);
#endif
}

void applyQt(iReg tStart, iReg tEnd, const lapack_int* RESTRICT sizeJ,
             const lapack_int* RESTRICT sizeI, const std::size_t *qStart,
             double *Ahat, double *tau, double *a0k,
             lapack_int ncolsRHS, iReg ldc, double *work, lapack_int lwork,
             lapack_int &info) {

    char side = 'L';
    char trans = 'T';

    for (iReg i = tStart; i < tEnd; ++i) {
        const lapack_int ofA0k = sizeJ[i];
        const lapack_int nrows = sizeI[i + 1] - ofA0k;
        const lapack_int ncols = ncolsRHS;
        const lapack_int nrefl = sizeJ[i + 1] - ofA0k;
        const lapack_int LDA   = sizeI[i + 1];
        const lapack_int LDC   = static_cast<lapack_int>(ldc);
        const lapack_int ofTau = ofA0k;

        if (nrefl == 1 && ncols == 1) {
            if (nrows > 1) {
                lapack_int one = 1;
                double* v_ptr = Ahat + qStart[i] + ofA0k;
                const double save_v0 = v_ptr[0];
                v_ptr[0] = 1.0;
#if defined(__clang__) && !defined(MATLAB_MEX_FILE)
                dlarf_(&side, &nrows, &one, v_ptr, &one, &tau[ofTau], a0k + ofA0k, &LDC, work, 1);
#else
                dlarf(&side, &nrows, &one, v_ptr, &one, &tau[ofTau], a0k + ofA0k, &LDC, work);
#endif
                v_ptr[0] = save_v0;
            }
            continue;
        }

#if defined(__clang__) && !defined(MATLAB_MEX_FILE)
        dormqr_(&side, &trans, &nrows, &ncols, &nrefl, Ahat + qStart[i] + ofA0k,
                &LDA, tau + ofTau, a0k + ofA0k, &LDC, work, &lwork, &info, 1, 1);
#else
        dormqr(&side, &trans, &nrows, &ncols, &nrefl, Ahat + qStart[i] + ofA0k,
               &LDA, tau + ofTau, a0k + ofA0k, &LDC, work, &lwork, &info);
#endif
        if (info != 0) {
            return;
        }
    }
    info = 0;
}

void computeNewQR(iReg t, const lapack_int *sizeI, const lapack_int *sizeJ, std::size_t *qStart,
                  double *Ahat, double *tau, double *R, lapack_int ldR, double *work,
                  lapack_int lwork, lapack_int &info) {

    const lapack_int oldSizeTau = sizeJ[t];
    const lapack_int colSizeB2  = sizeJ[t + 1] - oldSizeTau;
    const lapack_int rowSizeB   = sizeI[t + 1];
    const lapack_int rowSizeB2  = rowSizeB - oldSizeTau;

    qStart[t + 1] = qStart[t] + static_cast<std::size_t>(rowSizeB) * static_cast<std::size_t>(colSizeB2);
    const std::size_t startB  = qStart[t];
    const std::size_t startB2 = startB + static_cast<std::size_t>(oldSizeTau);

    if (colSizeB2 == 1) {
        if (rowSizeB2 <= 1) {
            tau[oldSizeTau] = 0.0;
        } else {
            lapack_int one = 1;
            dlarfg(&rowSizeB2, &Ahat[startB2], Ahat + startB2 + 1, &one, &tau[oldSizeTau]);
        }
        info = 0;
    } else {
        dgeqrf(&rowSizeB2, &colSizeB2, Ahat + startB2, &rowSizeB,
               tau + oldSizeTau, work, &lwork, &info);
        if (info != 0) {
            return;
        }
    }

    for (lapack_int j = 0; j < colSizeB2; ++j) {
        const lapack_int col = oldSizeTau + j;
        for (lapack_int i = 0; i <= col; ++i) {
            R[i + col * ldR] = Ahat[startB + static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * static_cast<std::size_t>(rowSizeB)];
        }
    }
}
