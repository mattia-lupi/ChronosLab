#include <vector>
#include <atomic>
#include <memory>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>
#include "blas.h"
#include "lapack.h"
#include "cpt_sam_adaptive_left.h"
#include "qr_functions.h"
#include "find_stuff.h"
#include "cpt_resRho.h"
#include "omp.h"

#ifdef SAM_PROFILE
#include <cstdio>
#endif

static bool is_finite_vec(const double *v, iReg n) {
    for (iReg i = 0; i < n; ++i) {
        if (!std::isfinite(v[i])) return false;
    }
    return true;
}

static void transpose_csc_smart(iReg n, const std::size_t *jc, const std::size_t *ir, const double *val,
                                    iReg nthread, std::vector<std::size_t> &jcT, std::vector<std::size_t> &irT,
                                    std::vector<double> &valT, const std::size_t *&out_jc,
                                    const std::size_t *&out_ir, const double *&out_val) {
    const std::size_t nnz = jc[n];
    if (nthread > 1 && nnz >= 32768) {
        valT.resize(nnz);
        std::atomic<bool> is_sym(true);
        #pragma omp parallel num_threads(nthread)
        {
            #pragma omp for schedule(guided)
            for (iReg i = 0; i < n; ++i) {
                if (!is_sym.load(std::memory_order_relaxed)) continue;
                const std::size_t p_end = jc[i + 1];
                for (std::size_t p = jc[i]; p < p_end; ++p) {
                    const iReg r = static_cast<iReg>(ir[p]);
                    if (r == i) {
                        valT[p] = val[p];
                    } else {
                        const std::size_t *beg = ir + jc[r];
                        const std::size_t *end = ir + jc[r + 1];
                        const std::size_t *it = std::lower_bound(beg, end, static_cast<std::size_t>(i));
                        if (it == end || *it != static_cast<std::size_t>(i)) {
                            is_sym.store(false, std::memory_order_relaxed);
                            break;
                        }
                        valT[p] = val[jc[r] + static_cast<std::size_t>(it - beg)];
                    }
                }
            }
        }
        if (is_sym.load(std::memory_order_relaxed)) {
            out_jc = jc;
            out_ir = ir;
            out_val = valT.data();
            return;
        }
    }

    jcT.assign(static_cast<std::size_t>(n) + 1, 0);
    for (std::size_t p = 0; p < nnz; ++p) {
        jcT[ir[p] + 1]++;
    }
    for (iReg i = 0; i < n; ++i) {
        jcT[static_cast<std::size_t>(i) + 1] += jcT[static_cast<std::size_t>(i)];
    }

    irT.resize(nnz);
    valT.resize(nnz);
    std::vector<std::size_t> pos(jcT.begin(), jcT.begin() + n);
    for (iReg j = 0; j < n; ++j) {
        const std::size_t p_end = jc[j + 1];
        for (std::size_t p = jc[j]; p < p_end; ++p) {
            const std::size_t dst = pos[ir[p]]++;
            irT[dst] = static_cast<std::size_t>(j);
            valT[dst] = val[p];
        }
    }
    out_jc = jcT.data();
    out_ir = irT.data();
    out_val = valT.data();
}

void cpt_sam_adaptive_csc(const std::size_t *iatk_in, const std::size_t *jak_in, const double *coefkT_in,
                          const std::size_t *iat0_in, const std::size_t *ja0_in, const double *coef0_in,
                          iReg nthread, iReg n_step, iReg step_size, double eps, iReg nn_A,
                          bool isLeft, SamAdaptiveCscOutput &out) {

    if (nn_A <= 0) {
        out.jcN.assign(1, 0);
        out.colSize.clear();
        out.storageJ.clear();
        out.storageN.clear();
        out.maxJsize = 0;
        out.avg_resRelNorm = 0.0;
        return;
    }

    nthread = (nthread > 0) ? nthread : omp_get_max_threads();
    if (nthread < 1) nthread = 1;

    std::vector<std::size_t> akT_jc, akT_ir, a0T_jc, a0T_ir;
    std::vector<double> akT_val, a0T_val;
    const std::size_t *iatk = iatk_in;
    const std::size_t *jak  = jak_in;
    const double *coefkT    = coefkT_in;
    const std::size_t *iat0 = iat0_in;
    const std::size_t *ja0  = ja0_in;
    const double *coef0     = coef0_in;

    if (isLeft && n_step > 0 && step_size > 0) {
        transpose_csc_smart(nn_A, iatk_in, jak_in, coefkT_in, nthread, akT_jc, akT_ir, akT_val, iatk, jak, coefkT);
        transpose_csc_smart(nn_A, iat0_in, ja0_in, coef0_in, nthread, a0T_jc, a0T_ir, a0T_val, iat0, ja0, coef0);
    }

    if (n_step <= 0 || step_size <= 0) {
        out.maxJsize = 1;
        out.jcN.resize(static_cast<std::size_t>(nn_A) + 1);
        out.colSize.assign(static_cast<std::size_t>(nn_A), 1);
        out.storageJ.resize(static_cast<std::size_t>(nn_A));
        out.storageN.assign(static_cast<std::size_t>(nn_A), 1.0);
        for (iReg i = 0; i < nn_A; ++i) {
            out.jcN[static_cast<std::size_t>(i)] = static_cast<std::size_t>(i);
            out.storageJ[static_cast<std::size_t>(i)] = i;
        }
        out.jcN[static_cast<std::size_t>(nn_A)] = static_cast<std::size_t>(nn_A);

        double total_rel = 0.0;
        #pragma omp parallel for num_threads(nthread) schedule(static) reduction(+:total_rel)
        for (iReg k = 0; k < nn_A; ++k) {
            std::size_t pk = iatk[k];
            const std::size_t pk_end = iatk[k + 1];
            std::size_t p0 = iat0[k];
            const std::size_t p0_end = iat0[k + 1];

            double norm_ak_sq = 0.0;
            double norm_a0_sq = 0.0;
            double diff_sq = 0.0;

            while (pk < pk_end && p0 < p0_end) {
                const iReg rk = static_cast<iReg>(jak[pk]);
                const iReg r0 = static_cast<iReg>(ja0[p0]);
                if (rk < r0) {
                    const double vk = coefkT[pk++];
                    norm_ak_sq += vk * vk;
                    diff_sq += vk * vk;
                } else if (r0 < rk) {
                    const double v0 = coef0[p0++];
                    norm_a0_sq += v0 * v0;
                    diff_sq += v0 * v0;
                } else {
                    const double vk = coefkT[pk++];
                    const double v0 = coef0[p0++];
                    const double d = vk - v0;
                    norm_ak_sq += vk * vk;
                    norm_a0_sq += v0 * v0;
                    diff_sq += d * d;
                }
            }
            while (pk < pk_end) {
                const double vk = coefkT[pk++];
                norm_ak_sq += vk * vk;
                diff_sq += vk * vk;
            }
            while (p0 < p0_end) {
                const double v0 = coef0[p0++];
                norm_a0_sq += v0 * v0;
                diff_sq += v0 * v0;
            }

            const double denom = std::sqrt(norm_ak_sq) + std::sqrt(norm_a0_sq);
            total_rel += (denom > 0.0) ? (2.0 * std::sqrt(diff_sq) / denom) : 0.0;
        }
        out.avg_resRelNorm = total_rel / static_cast<double>(nn_A);
        return;
    }

    const std::size_t *iatkT = iatk;
    const std::size_t *jakT  = jak;
    iReg dCol = 0, dCol0 = 0;

    std::vector<double> colANormVec(static_cast<std::size_t>(nn_A));
    double *colANorm = colANormVec.data();

    #pragma omp parallel num_threads(nthread)
    {
        iReg local_d_col = 0;
        iReg local_d0_col = 0;

        #pragma omp for schedule(static)
        for (iReg i = 0; i < nn_A; i++) {
            const std::size_t startCol = iatkT[i];
            lapack_int size = static_cast<lapack_int>(iatkT[i + 1] - startCol);
            if (static_cast<iReg>(size) > local_d_col) {
                local_d_col = static_cast<iReg>(size);
            }

            lapack_int one = 1;
            const double norm = dnrm2(&size, &(coefkT[startCol]), &one);
            colANorm[i] = norm * norm;

            const iReg size0 = static_cast<iReg>(iat0[i + 1] - iat0[i]);
            if (size0 > local_d0_col) {
                local_d0_col = size0;
            }
        }

        #pragma omp critical
        {
            if (local_d_col > dCol)  dCol = local_d_col;
            if (local_d0_col > dCol0) dCol0 = local_d0_col;
        }
    }

    const int64_t maxJsize64 = static_cast<int64_t>(n_step) * static_cast<int64_t>(step_size);
    const iReg maxJsize = static_cast<iReg>(maxJsize64);
    const std::size_t storageCap = static_cast<std::size_t>(maxJsize64) * static_cast<std::size_t>(nn_A);

    out.maxJsize = maxJsize;
    out.colSize.assign(static_cast<std::size_t>(nn_A), 0);
    out.storageJ.resize(storageCap);
    out.storageN.resize(storageCap);
    iReg *storageJsize = out.colSize.data();
    iReg *storageJ     = out.storageJ.data();
    double *storageN   = out.storageN.data();

    out.avg_resRelNorm = 0.0;

    const iReg maxISize = static_cast<iReg>(std::min<int64_t>(nn_A, maxJsize64 * static_cast<int64_t>(dCol)));
    const iReg maxLSize = static_cast<iReg>(std::min<int64_t>(nn_A, maxJsize64 * static_cast<int64_t>(dCol + dCol0)));
    const iReg maxJtildeSize = static_cast<iReg>(std::min<int64_t>(nn_A, static_cast<int64_t>(maxLSize) * static_cast<int64_t>(dCol)));

    char side  = 'L';
    char trans = 'T';
    const lapack_int M_query = std::max<lapack_int>(1, std::max<lapack_int>(maxISize, maxJsize));
    const lapack_int N_query = std::max<lapack_int>(1, static_cast<lapack_int>(step_size));
    const lapack_int K_query = std::min<lapack_int>(maxISize, maxJsize);
    const lapack_int mxJ = static_cast<lapack_int>(maxJsize);
    lapack_int lwork = -1;
    lapack_int info = 0;
    double work_query = 0.0, work_query1 = 0.0, dummy = 0.0;

#if defined(__clang__) && !defined(MATLAB_MEX_FILE)
    dormqr_(&side, &trans, &M_query, &N_query, &K_query, &dummy, &M_query,
            &dummy, &dummy, &M_query, &work_query1, &lwork, &info, 1, 1);
#else
    dormqr(&side, &trans, &M_query, &N_query, &K_query, &dummy, &M_query,
           &dummy, &dummy, &M_query, &work_query1, &lwork, &info);
#endif
    if (info != 0) {
        throw std::runtime_error("dormqr workspace query failed with info = " + std::to_string(info));
    }

    dgeqrf(&M_query, &mxJ, &dummy, &M_query, &dummy, &work_query, &lwork, &info);
    if (info != 0) {
        throw std::runtime_error("dgeqrf workspace query failed with info = " + std::to_string(info));
    }

    lwork = std::max<lapack_int>({1, static_cast<lapack_int>(work_query), static_cast<lapack_int>(work_query1)});

    double total_resRelNorm = 0.0;

    #pragma omp parallel num_threads(nthread) reduction(+:total_resRelNorm)
    {
        std::vector<std::size_t> qStartVec(static_cast<std::size_t>(n_step) + 1);
        std::vector<lapack_int> sizeIVec(static_cast<std::size_t>(n_step) + 1);
        std::vector<lapack_int> sizeJVec(static_cast<std::size_t>(n_step) + 2);

        std::vector<iReg> JtildeVec(static_cast<std::size_t>(maxJtildeSize));
        std::vector<iReg> IVec(static_cast<std::size_t>(maxISize));
        std::vector<iReg> JVec(static_cast<std::size_t>(maxJsize));
        std::vector<iReg> LVec(static_cast<std::size_t>(maxLSize));
        std::vector<double> AhatVec(static_cast<std::size_t>(maxISize) * static_cast<std::size_t>(maxJsize));

        std::vector<double> scoresVec(static_cast<std::size_t>(maxJtildeSize));
        std::vector<double> qtA0kVec(static_cast<std::size_t>(maxISize));
        std::vector<double> mHatVec(static_cast<std::size_t>(maxJsize));
        std::vector<double> mHatPrevVec(static_cast<std::size_t>(maxJsize));
        std::vector<double> A0kVec(static_cast<std::size_t>(nn_A), 0.0);
        std::vector<iReg> A0k_idxVec(static_cast<std::size_t>(dCol0) + 1, 0);
        std::vector<uint8_t> JtildeWorkVec(static_cast<std::size_t>(nn_A), 0);
        std::vector<iReg> findIWorkVec(static_cast<std::size_t>(nn_A), 0);
        std::unique_ptr<iReg[]> posInIVec(new iReg[static_cast<std::size_t>(nn_A)]);
        std::vector<double> resVec(static_cast<std::size_t>(nn_A), 0.0);
        std::vector<iReg> resIdxVec(static_cast<std::size_t>(maxLSize));
        std::vector<uint32_t> resMarkVec(static_cast<std::size_t>(nn_A), 0);

        std::vector<double> tauVec(static_cast<std::size_t>(maxJsize));
        std::vector<double> RVec(static_cast<std::size_t>(maxJsize) * static_cast<std::size_t>(maxJsize));
        std::vector<std::size_t> jatAJVec(static_cast<std::size_t>(maxJsize) + 1);
        std::vector<const std::size_t*> iaAJVec(static_cast<std::size_t>(maxJsize));
        std::vector<const double*> coefAJVec(static_cast<std::size_t>(maxJsize));
        std::vector<double> workVec(static_cast<std::size_t>(lwork));
        std::vector<std::pair<iReg, double>> sortBuf;

        std::size_t *qStart      = qStartVec.data();
        lapack_int *sizeI        = sizeIVec.data();
        lapack_int *sizeJ        = sizeJVec.data();
        iReg *Jtilde             = JtildeVec.data();
        iReg *I                  = IVec.data();
        iReg *J                  = JVec.data();
        double *scores           = scoresVec.data();
        double *qtA0k            = qtA0kVec.data();
        double *mHat             = mHatVec.data();
        double *mHatPrev         = mHatPrevVec.data();
        double *A0k              = A0kVec.data();
        iReg *A0k_idx            = A0k_idxVec.data();
        iReg A0k_nnz             = 0;

        uint8_t *JtildeWork      = JtildeWorkVec.data();
        iReg *findIWork          = findIWorkVec.data();
        iReg *posInI             = posInIVec.get();
        double *res              = resVec.data();
        iReg *resIdx             = resIdxVec.data();
        uint32_t *resMark        = resMarkVec.data();
        uint32_t wsTag           = 0;
        iReg *L                  = LVec.data();
        double *Ahat             = AhatVec.data();
        std::size_t *jatAJ       = jatAJVec.data();
        const std::size_t **iaAJ = iaAJVec.data();
        const double **coefAJ    = coefAJVec.data();
        double *tau              = tauVec.data();
        double *R                = RVec.data();
        double *work             = workVec.data();
        iReg usedL               = 0;

        #pragma omp for schedule(dynamic, 16)
        for (iReg k = 0; k < nn_A; ++k) {
            const double normA0k = fullA0k(iat0, ja0, coef0, k, A0k, A0k_idx, A0k_nnz);

            double resRelNorm = (normA0k > 0.0) ? 2.0 : 0.0;
            double resNorm = normA0k;
            iReg JtildeSize = 0;

            qStart[0] = 0;
            sizeI[0] = 0;
            sizeJ[0] = 0;
            sizeJ[1] = 1;
            jatAJ[0] = 0;
            J[0] = k;

            iReg n2 = 1, n2old = 0;
            iReg oldSizeI, sizeIcurr = 0;
            std::size_t Astart = 0;

            for (iReg t = 0; t < n_step; ++t) {
                oldSizeI = sizeIcurr;
                findNonZeroInColJ(J, iatk, jak, n2old, n2, I, sizeIcurr, findIWork, k + 1);
                for (iReg i = oldSizeI; i < sizeIcurr; ++i) {
                    posInI[I[i]] = i;
                }
                sizeI[t + 1] = sizeIcurr;

                if (t == 0 && sizeIcurr == 0) {
                    n2 = 0;
                    resRelNorm = (normA0k > 0.0) ? 2.0 : 0.0;
                    break;
                }

                // Underdetermined block cannot yield full-rank R; keep step t-1 solution
                if (sizeIcurr < n2) {
                    n2 = n2old;
                    break;
                }

                double prevResRelNorm = resRelNorm;
                if (t > 0) {
                    std::memcpy(mHatPrev, mHat, static_cast<std::size_t>(n2old) * sizeof(double));
                }

                getA0k(qtA0k, I, sizeIcurr, oldSizeI, A0k);

                getAhat_direct(posInI, sizeIcurr, J, n2old, n2, iatkT, jakT, coefkT, Ahat, Astart);

                lapack_int local_info = 0;
                if (t == 0) {
                    computeFirstQR(Ahat, sizeIcurr, n2, R, maxJsize, tau, work, lwork, local_info);
                    if (local_info != 0) {
                        n2 = 0;
                        resRelNorm = (normA0k > 0.0) ? 2.0 : 0.0;
                        break;
                    }
                    qStart[t + 1] = static_cast<std::size_t>(sizeIcurr) * static_cast<std::size_t>(n2);
                    applyFirstQt(Ahat, sizeIcurr, n2, tau, qtA0k, work, lwork, local_info);
                    if (local_info != 0) {
                        n2 = 0;
                        resRelNorm = (normA0k > 0.0) ? 2.0 : 0.0;
                        break;
                    }
                } else {
                    applyQt(0, t, sizeJ, sizeI, qStart, Ahat, tau, Ahat + qStart[t],
                            n2 - n2old, sizeIcurr, work, lwork, local_info);
                    if (local_info != 0) {
                        n2 = n2old;
                        resRelNorm = prevResRelNorm;
                        break;
                    }

                    computeNewQR(t, sizeI, sizeJ, qStart, Ahat, tau, R, maxJsize, work, lwork, local_info);
                    if (local_info != 0) {
                        n2 = n2old;
                        resRelNorm = prevResRelNorm;
                        break;
                    }

                    applyQt(t, t + 1, sizeJ, sizeI, qStart, Ahat, tau, qtA0k, 1,
                            sizeIcurr, work, lwork, local_info);
                    if (local_info != 0) {
                        n2 = n2old;
                        resRelNorm = prevResRelNorm;
                        break;
                    }
                }

                std::memcpy(mHat, qtA0k, static_cast<std::size_t>(n2) * sizeof(double));
                applyR(n2, R, maxJsize, mHat, local_info);

                if (local_info != 0 || !is_finite_vec(mHat, n2)) {
                    if (t == 0) {
                        n2 = 0;
                        resRelNorm = (normA0k > 0.0) ? 2.0 : 0.0;
                    } else {
                        std::memcpy(mHat, mHatPrev, static_cast<std::size_t>(n2old) * sizeof(double));
                        n2 = n2old;
                        resRelNorm = prevResRelNorm;
                    }
                    break;
                }

                getAJ(J, n2old, n2, iatkT, jakT, coefkT, iaAJ, coefAJ, jatAJ);

                cptRes(nn_A, n2, jatAJ, iaAJ, coefAJ, mHat, A0k_idx, A0k, A0k_nnz,
                       normA0k, res, L, usedL, resRelNorm, resNorm, resIdx, resMark, wsTag);

                if (resRelNorm < eps) {
                    break;
                }

                if (t < n_step - 1) {
                    findJtilde(Jtilde, JtildeSize, L, usedL, iatk, jak, J, n2, JtildeWork);

                    if (JtildeSize == 0) {
                        break;
                    }

                    if (JtildeSize == 1) {
                        J[n2] = Jtilde[0];
                        n2old = n2;
                        n2++;
                        sizeJ[t + 2] = n2;
                        continue;
                    }

                    if (step_size == 1) {
                        const iReg best_idx = cptRhoJ2_direct_min(JtildeSize, iatkT, jakT, coefkT,
                                                                  res, colANorm, Jtilde);
                        J[n2] = Jtilde[best_idx];
                        n2old = n2;
                        n2++;
                        sizeJ[t + 2] = n2;
                    } else {
                        cptRhoJ2_direct(JtildeSize, scores, iatkT, jakT, coefkT,
                                        res, colANorm, Jtilde);
                        const iReg added = multiMinIdx(step_size, JtildeSize, Jtilde, scores, J + n2);
                        n2old = n2;
                        n2 += added;
                        sizeJ[t + 2] = n2;
                    }
                }
            }

            total_resRelNorm += resRelNorm;

            if (n2 > 0) {
                // Sort (J, mHat) ascending by row index so CSC output is sorted
                if (n2 > 1) {
                    if (n2 <= 32) {
                        for (iReg i = 1; i < n2; ++i) {
                            const iReg key_j = J[i];
                            const double key_m = mHat[i];
                            iReg p = i - 1;
                            while (p >= 0 && J[p] > key_j) {
                                J[p + 1] = J[p];
                                mHat[p + 1] = mHat[p];
                                --p;
                            }
                            J[p + 1] = key_j;
                            mHat[p + 1] = key_m;
                        }
                    } else {
                        sortBuf.resize(static_cast<std::size_t>(n2));
                        for (iReg i = 0; i < n2; ++i) {
                            sortBuf[i] = {J[i], mHat[i]};
                        }
                        std::sort(sortBuf.begin(), sortBuf.end(),
                                  [](const std::pair<iReg, double> &a, const std::pair<iReg, double> &b) {
                                      return a.first < b.first;
                                  });
                        for (iReg i = 0; i < n2; ++i) {
                            J[i] = sortBuf[i].first;
                            mHat[i] = sortBuf[i].second;
                        }
                    }
                }
                const std::size_t dst = static_cast<std::size_t>(k) * static_cast<std::size_t>(maxJsize);
                std::memcpy(&storageJ[dst], J, static_cast<std::size_t>(n2) * sizeof(iReg));
                std::memcpy(&storageN[dst], mHat, static_cast<std::size_t>(n2) * sizeof(double));
            }
            storageJsize[k] = n2;
        }
    }

    out.avg_resRelNorm = total_resRelNorm / static_cast<double>(nn_A);

    out.jcN.resize(static_cast<std::size_t>(nn_A) + 1);
    out.jcN[0] = 0;
    for (iReg i = 0; i < nn_A; ++i) {
        out.jcN[static_cast<std::size_t>(i) + 1] = out.jcN[static_cast<std::size_t>(i)] + static_cast<std::size_t>(storageJsize[i]);
    }
}

void scatter_sam_adaptive_csc(iReg nn_A, iReg nthread, bool isLeft, const SamAdaptiveCscOutput &out,
                              std::size_t *out_jc, std::size_t *out_ir, double *out_pr) {
    nthread = (nthread > 0) ? nthread : omp_get_max_threads();
    if (nthread < 1) nthread = 1;

    const iReg maxJsize = out.maxJsize;
    const iReg *storageJsize = out.colSize.data();
    const iReg *storageJ = out.storageJ.data();
    const double *storageN = out.storageN.data();
    const std::size_t *jcN = out.jcN.data();
    const std::size_t nnz_N = jcN[nn_A];

    if (!isLeft) {
        std::copy_n(jcN, static_cast<std::size_t>(nn_A) + 1, out_jc);
        if (nnz_N == 0) return;

        #pragma omp parallel for num_threads(nthread) schedule(static)
        for (iReg i = 0; i < nn_A; ++i) {
            const iReg nEnt = storageJsize[i];
            if (nEnt > 0) {
                const std::size_t dstOffset = jcN[i];
                const std::size_t srcOffset = static_cast<std::size_t>(i) * static_cast<std::size_t>(maxJsize);
                for (iReg p = 0; p < nEnt; ++p) {
                    out_ir[dstOffset + static_cast<std::size_t>(p)] = static_cast<std::size_t>(storageJ[srcOffset + static_cast<std::size_t>(p)]);
                }
                std::memcpy(&out_pr[dstOffset], &storageN[srcOffset], static_cast<std::size_t>(nEnt) * sizeof(double));
            }
        }
        return;
    }

    // Transpose Nt (cols are rows of N) directly into sorted CSC of N
    std::fill_n(out_jc, static_cast<std::size_t>(nn_A) + 1, 0);
    if (nnz_N == 0) return;

    for (iReg k = 0; k < nn_A; ++k) {
        const iReg nEnt = storageJsize[k];
        const std::size_t srcOffset = static_cast<std::size_t>(k) * static_cast<std::size_t>(maxJsize);
        for (iReg p = 0; p < nEnt; ++p) {
            out_jc[static_cast<std::size_t>(storageJ[srcOffset + static_cast<std::size_t>(p)]) + 1]++;
        }
    }
    for (iReg i = 0; i < nn_A; ++i) {
        out_jc[static_cast<std::size_t>(i) + 1] += out_jc[static_cast<std::size_t>(i)];
    }

    std::vector<std::size_t> pos(out_jc, out_jc + nn_A);
    for (iReg k = 0; k < nn_A; ++k) {
        const iReg nEnt = storageJsize[k];
        const std::size_t srcOffset = static_cast<std::size_t>(k) * static_cast<std::size_t>(maxJsize);
        for (iReg p = 0; p < nEnt; ++p) {
            const iReg col = storageJ[srcOffset + static_cast<std::size_t>(p)];
            const std::size_t dst = pos[col]++;
            out_ir[dst] = static_cast<std::size_t>(k);
            out_pr[dst] = storageN[srcOffset + static_cast<std::size_t>(p)];
        }
    }
}
