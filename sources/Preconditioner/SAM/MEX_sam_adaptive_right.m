function [N, res_norm] = MEX_sam_adaptive_right(Ak, A0, nthread, nstep, step_size, eps)

if ~isequal(size(Ak), size(A0)) || size(Ak, 1) ~= size(Ak, 2)
    error('MEX_sam_adaptive_right: Ak and A0 must be square matrices of the same size.');
end

n = size(Ak, 1);
if n == 0
    N = sparse(0, 0);
    res_norm = 0;
    return;
end

if nstep < 1 || step_size < 1
    N = speye(n);
    num = sqrt(full(sum((Ak - A0).^2, 1)));
    den = sqrt(full(sum(Ak.^2, 1))) + sqrt(full(sum(A0.^2, 1)));
    rel = zeros(1, n);
    nz = den > 0;
    rel(nz) = 2 * num(nz) ./ den(nz);
    res_norm = mean(rel);
    return;
end

[N, res_norm] = sam_adaptive_mex(Ak, A0, double(nthread), double(nstep), double(step_size), double(eps));

end
