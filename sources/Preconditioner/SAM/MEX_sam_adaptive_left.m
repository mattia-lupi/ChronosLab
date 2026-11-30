function [N, res_norm] = MEX_sam_adaptive_left(Ak, A0, nthread, nstep, step_size, eps)

if ~isequal(size(Ak), size(A0)) || size(Ak, 1) ~= size(Ak, 2)
    error('MEX_sam_adaptive_left: Ak and A0 must be square matrices of the same size.');
end

n = size(Ak, 1);
if n == 0
    N = sparse(0, 0);
    res_norm = 0;
    return;
end

if nstep < 1 || step_size < 1
    N = speye(n);
    num = sqrt(full(sum((Ak - A0).^2, 2)));
    den = sqrt(full(sum(Ak.^2, 2))) + sqrt(full(sum(A0.^2, 2)));
    rel = zeros(n, 1);
    nz = den > 0;
    rel(nz) = 2 * num(nz) ./ den(nz);
    res_norm = mean(rel);
    return;
end

% Left SAM solves min ||N * Ak - A0||_F via in-MEX transpose
[N, res_norm] = sam_adaptive_mex(Ak, A0, double(nthread), double(nstep), double(step_size), double(eps), true);

end
