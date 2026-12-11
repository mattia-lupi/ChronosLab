% Compute the near null kernel of the preconditioned matrix F*A*F', starting from V0
% input: A, F, V0, param
% output: V, lambda, res

function [V, lambda, res] = tspace(V0_input, A, smootherOp, param, verb)

if nargin < 5
   verb = 1;
end

% Mandatory parameters
ntv         = param.ntv;
itmax       = param.itmax;
tol         = param.tol;
method      = param.method;
init_approx = param.init_approx;

% Optional parameters
if (isfield(param, 'ritz_freq'))
   ritz_freq = param.ritz_freq;
else
   ritz_freq = 1;
end
if (isfield(param, 'dual_orth'))
   dual_orth = param.dual_orth;
else
   dual_orth = true;
end

% Initial test space
n = size(A,1);
if (isempty(V0_input))
   rng_stream = RandStream('mt19937ar', 'Seed', 0);
   V0 = rand(rng_stream, n, ntv);
else
   n1 = size(V0_input, 1);
   n2 = size(V0_input, 2);
   if (n1 ~= n)
       error('Initial near null kernel: wrong dimensions');
   end
   if (n2 < ntv)
      rng_stream = RandStream('mt19937ar', 'Seed', 0);
      V0 = [V0_input, rand(rng_stream, n, ntv-n2)];
   elseif (n2 > ntv)
      V0 = V0_input(:, 1:ntv);
   else
      V0 = V0_input;
   end
end

switch lower(method)
   case 'none'  % Non-Generalized SRQCG
      % Just orthonormalize initial V0
      [V,~] = qr(V0,0);
      lambda = zeros(ntv,1);
      res    = zeros(ntv,2);
   case 'smoothing'  % Simple smoothing of the input V0
      % Just orthonormalize initial V0
      smooth = @(x) x - smootherOp.omega*smootherOp.right*(smootherOp.left*(A*x));
      [V, ~, res] = simple_smoothing(V0,smooth,itmax,tol,verb);
      [V,~] = qr(V,0);
      lambda = zeros(ntv,1);
      res = [nan(ntv,1), res];
   case 'ng-srqcg'  % Non-Generalized SRQCG
      % Define the matrix vector operation
      ProdMat = @(x) A*x;
      % Define the preconditioner applicarion
      Prec = @(x) smootherOp.right*(smootherOp.left*x);
      % Apply 1 step of smoothing to remove Dirichlet nodes
      V0 = V0 - smootherOp.omega*Prec(ProdMat(V0));
      % Orthonormalize
      [V0,~] = qr(V0,0);
      % Call SRQCG
      [V, lambda, ~, res] = NG_SRQCG(V0, ProdMat, Prec, itmax, tol, ritz_freq, verb);
      [V,~] = qr(V,0);
   case 'srqcg'
      % Define preconditioned matrix vector operation
      ProdMat = @(x) smootherOp.left*(A*(smootherOp.right*x));
      % Define initial test vector space applying inv(F') or its approximation
      V0 = cpt_initApp(init_approx,smootherOp.right,V0,verb);
      % Apply 1 step of smoother to remove Dirichlet nodes
      V0 = V0 - smootherOp.omega*ProdMat(V0);
      % Orthonormalize
      [V0,~] = qr(V0,0);
      % Call SRQCG
      [V, lambda, ~, res] = SRQCG(V0, ProdMat, itmax, tol, ritz_freq, verb);
      % Apply F'
      V = smootherOp.right*V;
      % Orthonormalize
      [V,~] = qr(V,0);
   case 'lobpcg'
      % Define preconditioned matrix vector operation
      ProdMat = @(x) smootherOp.left*(A*(smootherOp.right*x));
      % Define initial test vector space applying inv(F') or its approximation
      V0 = cpt_initApp(init_approx,smootherOp.right,V0,verb);
      % Apply 1 step of smoother to remove Dirichlet nodes
      V0 = V0 - smootherOp.omega*ProdMat(V0);
      % Orthonormalize
      [V0,~] = qr(V0,0);
      % Call LOBPCG
      [~,lambda,V,resnorm_vec,lambda_vec,~] = lobpcg(ProdMat,[],[],[],V0,false,...
                                                     true,itmax,tol,7,verb);
      res = compute_rel_res(lambda_vec, resnorm_vec(end,:)');
      % Apply F'
      V = smootherOp.right*V;
      % Orthonormalize
      [V,~] = qr(V,0);
   case 'ng-lanczos'
      % Define preconditioned matrix vector operation
      ProdMat = @(x) A*x;
      % Apply 1 step of smoother to remove Dirichlet nodes
      V0 = V0 - smootherOp.omega*smootherOp.right*(smootherOp.left*ProdMat(V0));
      % Orthonormalize
      [V0,~] = qr(V0,0);
      % Call Lanczos
      [~, lambda, V, resV, resS, ~] = Lanczos(ProdMat, V0, itmax, tol, false, verb);
      res = compute_rel_res(resS, resV);
      % Orthonormalize
      [V,~] = qr(V,0);
   case 'lanczos'
      % Define preconditioned matrix vector operation
      ProdMat = @(x) smootherOp.left*(A*(smootherOp.right*x));
      % Define initial test vector space applying inv(F') or its approximation
      V0 = cpt_initApp(init_approx,smootherOp.right,V0,verb);
      % Apply 1 step of smoother to remove Dirichlet nodes
      V0 = V0 - smootherOp.omega*ProdMat(V0);
      % Orthonormalize
      [V0,~] = qr(V0,0);
      % Call Lanczos
      [~, lambda, V, resV, resS, ~] = Lanczos(...
                                 ProdMat, V0, itmax, tol, false, verb);
      % Apply F'
      V = smootherOp.right*V;
      res = compute_rel_res(resS, resV);
      % Orthonormalize
      [V,~] = qr(V,0);
   case 'arnoldi'
      % Define preconditioned matrix vector operation
      ProdMat = @(x) smootherOp.right*(smootherOp.left*(A*x));
      % Apply 1 step of smoother to remove Dirichlet nodes
      V0 = V0 - smootherOp.omega*ProdMat(V0);
      % Orthonormalize
      [V0,~] = qr(V0,0);
      % Call Arnoldi
      [V, lambda, ~, res] = Arnoldi(V0, ProdMat, itmax, ntv, dual_orth, verb);
      % Orthonormalize
      [V,~] = qr(V,0);

   case 'block_arnoldi'
      ProdMat = @(x) smootherOp.right*(smootherOp.left*(A*x));
      % Apply 1 damped smoothing step to remove Dirichlet/high-frequency modes
      V0 = V0 - smootherOp.omega*ProdMat(V0);
      if isfield(param, 'ritz_freq')
         ba_ritz_freq = ritz_freq;
      else
         ba_ritz_freq = [];
      end
      [~, lambda, V, res_vec, ~, ~] = ...
         block_arnoldi(ProdMat, V0, itmax, tol, false, verb, ba_ritz_freq);
      res = [nan(numel(lambda),1), res_vec];
   otherwise
      error('Not existing method');
end

end

function res = compute_rel_res(lam_hist, res_vec)
   if size(lam_hist, 1) >= 2
      res_lam = abs(lam_hist(end,:) - lam_hist(end-1,:))' ./ max(abs(lam_hist(end,:))', eps);
   else
      res_lam = nan(numel(res_vec), 1);
   end
   res = [res_lam, res_vec(:)];
end
