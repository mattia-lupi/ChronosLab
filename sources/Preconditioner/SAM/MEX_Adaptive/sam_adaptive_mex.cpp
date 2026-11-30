#include "mex.h"
#include "cpt_sam_adaptive_left.h"

#include <algorithm>
#include <climits>
#include <cstddef>
#include <type_traits>

static_assert(std::is_same<mwIndex, std::size_t>::value,
              "sam_adaptive_mex requires 64-bit -R2018a mwIndex matching std::size_t");

namespace {

void validate_square_sparse_real_double(const mxArray* mat, const char* name, mwSize& out_n)
{
    if (!mxIsSparse(mat) || !mxIsDouble(mat) || mxIsComplex(mat) ||
        mxGetNumberOfDimensions(mat) != 2) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:invalidInput",
                          "%s must be a 2-D real double sparse matrix.", name);
    }
    const mwSize m = mxGetM(mat);
    const mwSize n = mxGetN(mat);
    if (m != n) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:nonSquare",
                          "%s must be square (got %llu-by-%llu).",
                          name, static_cast<unsigned long long>(m),
                          static_cast<unsigned long long>(n));
    }
    if (n > static_cast<mwSize>(INT_MAX)) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:tooLarge",
                          "%s dimension exceeds 32-bit index limit.", name);
    }
    out_n = n;
}

double get_real_scalar(const mxArray* arr, const char* name)
{
    if (!mxIsNumeric(arr) || mxIsComplex(arr) || mxGetNumberOfElements(arr) != 1) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:invalidScalar",
                          "%s must be a real numeric scalar.", name);
    }
    return mxGetScalar(arr);
}

} // namespace

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[])
{
    if (nrhs < 6 || nrhs > 7) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:badArgCount",
                          "Usage: [N, res_norm] = sam_adaptive_mex(Ak, A0, nthread, nstep, step_size, eps, [isLeft]).");
    }
    if (nlhs > 2) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:badArgCount",
                          "At most 2 output arguments are supported.");
    }

    mwSize n_ak = 0, n_a0 = 0;
    validate_square_sparse_real_double(prhs[0], "Ak", n_ak);
    validate_square_sparse_real_double(prhs[1], "A0", n_a0);
    if (n_ak != n_a0) {
        mexErrMsgIdAndTxt("sam_adaptive_mex:sizeMismatch",
                          "Ak and A0 must have identical dimensions.");
    }

    const int nthread   = static_cast<int>(get_real_scalar(prhs[2], "nthread"));
    const int n_step    = static_cast<int>(get_real_scalar(prhs[3], "nstep"));
    const int step_size = static_cast<int>(get_real_scalar(prhs[4], "step_size"));
    const double eps    = get_real_scalar(prhs[5], "eps");

    bool isLeft = false;
    if (nrhs == 7) {
        if (mxIsLogicalScalar(prhs[6])) {
            isLeft = mxIsLogicalScalarTrue(prhs[6]);
        } else {
            isLeft = (get_real_scalar(prhs[6], "isLeft") != 0.0);
        }
    }

    const iReg nn_A = static_cast<iReg>(n_ak);
    if (nn_A == 0) {
        plhs[0] = mxCreateSparse(0, 0, 1, mxREAL);
        if (nlhs > 1) {
            plhs[1] = mxCreateDoubleScalar(0.0);
        }
        return;
    }

    const mwIndex* ak_jc  = mxGetJc(prhs[0]);
    const mwIndex* ak_ir  = mxGetIr(prhs[0]);
    const double*  ak_val = mxGetDoubles(prhs[0]);

    const mwIndex* a0_jc  = mxGetJc(prhs[1]);
    const mwIndex* a0_ir  = mxGetIr(prhs[1]);
    const double*  a0_val = mxGetDoubles(prhs[1]);

    SamAdaptiveCscOutput out;
    cpt_sam_adaptive_csc(ak_jc, ak_ir, ak_val,
                         a0_jc, a0_ir, a0_val,
                         nthread, n_step, step_size, eps, nn_A, isLeft, out);

    const mwSize nnz_N = static_cast<mwSize>(out.jcN[static_cast<std::size_t>(nn_A)]);
    const mwSize nzmax = (nnz_N > 0) ? nnz_N : 1;

    plhs[0] = mxCreateSparse(n_ak, n_ak, nzmax, mxREAL);
    mwIndex* out_jc = mxGetJc(plhs[0]);
    mwIndex* out_ir = mxGetIr(plhs[0]);
    double*  out_pr = mxGetDoubles(plhs[0]);

    scatter_sam_adaptive_csc(nn_A, nthread, isLeft, out, out_jc, out_ir, out_pr);

    if (nlhs > 1) {
        plhs[1] = mxCreateDoubleScalar(out.avg_resRelNorm);
    }
}
