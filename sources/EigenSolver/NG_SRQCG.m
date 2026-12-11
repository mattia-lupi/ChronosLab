%-----------------------------------------------------------------------------------------
% Simultaneous Rayleigh quotient minimization through Conjugate Gradient
%
% This function computes the smallest eigenpairs of the generalized eigenproblem:
%
% A*x = lambda*M*x
%
% Input variables:
%
% V0         initial approximation of the smallest eigenvectors
% ProdMat    function handle representing the matrix by vector product (A*x)
% Prec       function handle representing the preconditioner application (M*x)
% itmax      maximum number of iteration
% tol        exit tolerance on the maximum relative eigenvalue residual
% ritz_freq  frequency of the Rayleigh Ritz orthonormalization
%
% Output variables:
%
% Zk         set of approximate smallest eignevectors (same number of columns as V0)
% qk         set of approximate smallest eignevalues
% iter       number of iterations performed
% resid      relative residual on eigenvalue and eigenvectors
%
%-----------------------------------------------------------------------------------------

function [Zk,qk,iter,resid] = NG_SRQCG(V0,ProdMat,Prec,itmax,tol,ritz_freq,verb)

% Get dimensions
[nn,mm] = size(V0);

% Orthogonalize initial test space
[Zk,~] = qr(V0,0);

% Init GCRay
iter = 0;
NRM_res = 2.*tol;

% Preallocate some array
a = zeros(mm,1);
b = zeros(mm,1);
c = zeros(mm,1);
d = zeros(mm,1);
e = zeros(mm,1);
f = zeros(mm,1);
beta = zeros(mm,1);
qk = zeros(mm,1);
Rk = zeros(nn,mm);
Pk = zeros(nn,mm);
Wk = zeros(nn,mm);
resid_vec = zeros(mm,1);
resid_lam = zeros(mm,1);

% Initialize Eig_CG
AZk = ProdMat(Zk);
for i = 1:mm
   f(i) = Zk(:,i)'*Zk(:,i);
   qk(i) = Zk(:,i)'*AZk(:,i) / f(i);
   Rk(:,i) = AZk(:,i) - qk(i)*Zk(:,i);
   Pk(:,i) = 2*Prec(Rk(:,i)) / f(i);
end

while NRM_res > tol && iter < itmax

   iter = iter + 1;
   if mod(iter,max(1,floor(itmax/10))) == 0
      if verb
         fprintf('SRQCG iter %5d out of %5d | NRM_res: %15.6e\n',iter,itmax,NRM_res)
      end
   end
   APk = ProdMat(Pk);
   for i = 1:mm
      a(i) = Pk(:,i)'*AZk(:,i);
      b(i) = Pk(:,i)'*APk(:,i);
      c(i) = Pk(:,i)'*Zk(:,i);
      d(i) = Pk(:,i)'*Pk(:,i);
      e(i) = Zk(:,i)'*AZk(:,i);
   end

   lin   = d.*e - b.*f;
   denom = b.*c - a.*d;
   const = a.*f - c.*e;
   Delta = max(lin.^2 - 4*denom.*const, 0);
   sqrtD = sqrt(Delta);
   alpha = zeros(mm, 1);
   % Search minimum eigenvalue
   for i = 1:mm
      if d(i) <= eps^2 || abs(denom(i)) <= eps * max([abs(b(i)*c(i)), abs(a(i)*d(i)), 1])
         alpha(i) = 0;
      elseif lin(i) >= 0
         alpha(i) = 0.5 * (lin(i) + sqrtD(i)) / denom(i);
      else
         qden = lin(i) - sqrtD(i);
         if abs(qden) > eps
            alpha(i) = 2 * const(i) / qden;
         end
      end
      Zk(:,i)  = Zk(:,i)  + alpha(i)*Pk(:,i);
      AZk(:,i) = AZk(:,i) + alpha(i)*APk(:,i);
   end

   % Normalization step
   if mod(iter,ritz_freq) == 0
      % Search on Ritz space
      [Zk, R_z] = qr(Zk, 0);
      if rcond(R_z) > 1e-12
         AZk = AZk / R_z;
      else
         AZk = ProdMat(Zk);
      end
      A_ritz = Zk' * AZk;
      A_ritz = 0.5 * (A_ritz + A_ritz');
      [V_r, D_r] = eig(A_ritz);
      [~, perm] = sort(diag(D_r), 'ascend');
      V_r = V_r(:, perm);
      Zk  = Zk  * V_r;
      AZk = AZk * V_r;
      f(:) = 1;
      Pk  = Pk  * V_r;
      APk = APk * V_r;
      for i = 1:mm
         b(i) = Pk(:,i)' * APk(:,i);
      end
   else
      % Simply Normalize
      for i = 1:mm
         f(i) = Zk(:,i)'*Zk(:,i);
      end
   end

   qkm1 = qk;
   for i = 1:mm
      qk(i) = Zk(:,i)'*AZk(:,i) / f(i);
      Rk(:,i) = AZk(:,i) - qk(i)*Zk(:,i);
      Wk(:,i) = 2*Rk(:,i) / f(i);
      Wk(:,i) = Prec(Wk(:,i));
      if abs(b(i)) > eps
         beta(i) = -Wk(:,i)'*APk(:,i) / b(i);
      else
         beta(i) = 0;
      end
      Pk(:,i) = Wk(:,i) + beta(i)*Pk(:,i);
      resid_vec(i) = norm(Rk(:,i)) / max(norm(AZk(:,i)), eps);
      resid_lam(i) = abs(qkm1(i)-qk(i)) / max(abs(qk(i)), eps);
   end
   NRM_res = max(resid_lam);
end

resid = [resid_lam,resid_vec];

return
