function [vec, val, iter, resid] = Arnoldi(V0,ProdMat,m,ntv,dual_orth,~)

n = size(V0, 1);
if ntv > n
   error('Arnoldi:InvalidNtv', 'Requested ntv (%d) exceeds matrix dimension (%d).', ntv, n);
end
m = min(max(m, ntv), n);
H = zeros(m);
V = zeros(n, m);

% Compress input test space with zero-norm fallback
startvec = sum(V0, 2);
nrm0 = norm(startvec);
if nrm0 <= eps
   startvec = randn(n, 1);
   nrm0 = norm(startvec);
end
V(:, 1) = startvec / nrm0;

m_eff = m;
h_last = 0;
for i = 1:m
   w = ProdMat(V(:, i));
   % First orthogonalization
   for j = 1:i
      H(j, i) = V(:, j)' * w;
      w = w - H(j, i) * V(:, j);
   end
   % Second orthogonalization
   if dual_orth
      for j = 1:i
         fac = V(:, j)' * w;
         H(j, i) = H(j, i) + fac;
         w = w - fac * V(:, j);
      end
   end
   h_next = norm(w);
   if i == m
      h_last = h_next;
      break;
   end
   h_scale = max(1, norm(H(1:i, 1:i), 'fro'));
   if h_next <= eps * h_scale
      if i >= ntv
         m_eff = i;
         h_last = 0;
         break;
      end
      H(i+1, i) = 0;
      V(:, i+1) = random_orth_vec(V(:, 1:i), n);
   else
      H(i+1, i) = h_next;
      V(:, i+1) = w / h_next;
   end
end

H = H(1:m_eff, 1:m_eff);
V = V(:, 1:m_eff);

% Real Schur decomposition preserves 2x2 conjugate blocks so vec stays real
[Us, Ts] = schur(H, 'real');
e = ordeig(Ts);
sub = diag(Ts, -1) ~= 0;
[~, perm] = sort(abs(e), 'ascend');
sel = close_schur_selection(sub, perm(1:min(ntv, m_eff)));
k_eff = sum(sel);
[Uo, To] = ordschur(Us, Ts, sel);
U1 = Uo(:, 1:k_eff);
T11 = To(1:k_eff, 1:k_eff);
vec = V * U1;

% Ritz values and exact Arnoldi residual norms without extra matvecs
[Y11, D11] = eig(T11);
val_raw = diag(D11);
[~, lperm] = sort(abs(val_raw), 'ascend');
val = val_raw(lperm);
Y11 = Y11(:, lperm);
lres = abs(h_last * (U1(end, :) * Y11))';
lres_rel = lres ./ max(abs(val), eps);
resid = [nan(k_eff, 1), lres_rel];

iter = m_eff;

end

function q = random_orth_vec(V_prev, n)
   while true
      q = randn(n, 1);
      for pass = 1:2
         q = q - V_prev * (V_prev' * q);
      end
      nrm = norm(q);
      if nrm > 1e-12
         q = q / nrm;
         return;
      end
   end
end

function sel = close_schur_selection(sub, indices)
   m = numel(sub) + 1;
   sel = false(m, 1);
   sel(indices) = true;
   for i = 1:m - 1
      if sub(i) && (sel(i) || sel(i + 1))
         sel(i) = true;
         sel(i + 1) = true;
      end
   end
end
