function [V, iter, res] = simple_smoothing(V0,smooth,itmax,tol,~)

iter = 0;
nrm_V = vecnorm(V0, 2, 1);
V = V0;
nz0 = nrm_V > 0;
V(:, nz0) = V0(:, nz0) ./ nrm_V(nz0);
nrm_Zold = nrm_V;
nrm_Z = nrm_V;
res = repmat(2 * tol, size(nrm_V));
while (iter < itmax && max(res) > tol)
   iter = iter + 1;
   Z = smooth(V);
   nrm_Z = vecnorm(Z, 2, 1);
   res = zeros(size(nrm_Z));
   nz = nrm_Z > 0;
   pos_old = nz & (nrm_Zold > 0);
   res(pos_old) = abs(nrm_Z(pos_old) - nrm_Zold(pos_old)) ./ nrm_Zold(pos_old);
   V(:, nz) = Z(:, nz) ./ nrm_Z(nz);
   nrm_Zold = nrm_Z;
end
res = nrm_Z';

end
