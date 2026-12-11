function [pnew,info,relres,niter,resvec] = SQMR(Afun,rhs,tol,itmax,lprec,rprec,x0,verb)

%%%%%%%%%%%%%%%%%%%%%
%% VETTORI SCRATCH
nn   = size(rhs,1);
d    = zeros(nn,1);
%%%%%%%%%%%%%%%%%%%%%

if nargin < 6 || isempty(rprec)
   rprec = @(x) x;
end

if nargin >= 7 && ~isempty(x0)
   pnew = x0;
else
   pnew = zeros(nn,1);
end

if nargin < 8
   verb = true;
end

clear resvec;
resvec = zeros(1,itmax);
info=0;
exit_test = false;
niter=0;
bnorm = norm(rhs);
if bnorm == 0
   pnew = zeros(nn,1);
   relres = 0;
   resvec = 0;
   return;
end

% Initial residual: r
r = rhs - Afun(pnew);
init_relres = norm(r)/bnorm;
if init_relres <= tol
   relres = init_relres;
   resvec = init_relres;
   return;
end
resvec(1) = init_relres;

% Smoothed QMR residual tracking: r_s = rhs - A*pnew
r_s = r;
Ad  = zeros(nn,1);

% Preconditioned residual: q
vscr = lprec(r);
q = rprec(vscr);

% Auxiliary variables
tau    = norm(vscr);
rho0   = r'*q;
theta0 = 0;

% Main loop
while ~exit_test && niter < itmax

   niter = niter + 1;

   % alpha = rho_0 / (q^T A q)
   Aq = Afun(q);
   sigma = q'*Aq;
   if abs(sigma) <= 1e-20*abs(rho0)
      fprintf('Small sigma %e\n',sigma)
      info=10;
      resvec(niter) = norm(r_s)/bnorm;
      break;
   end
   alpha=rho0/sigma;

   % r <-- r - alpha A q
   r = r - alpha*Aq;

   % Update theta, gamma e tau
   vscr   = lprec(r);
   theta1 = norm(vscr)/tau;
   gamma  = 1 / (sqrt(1+theta1*theta1));
   tau    = tau*theta1*gamma;

   % d <-- gamma^2 theta_0^2 d + gamma^2 alpha q
   c1 = gamma*gamma*theta0*theta0;
   c2 = gamma*gamma*alpha;
   d  = c1*d  + c2*q;
   Ad = c1*Ad + c2*Aq;
   theta0=theta1;

   %  pnew <-- pnew + d
   pnew = pnew + d;
   r_s  = r_s  - Ad;

   % Check convergence on smoothed residual and verify true residual before exit
   resnorm = norm(r_s)/bnorm;
   if resnorm <= tol
      r_true = rhs - Afun(pnew);
      true_resnorm = norm(r_true)/bnorm;
      if true_resnorm <= tol
         resnorm = true_resnorm;
         exit_test = true;
      else
         r_s = r_true;
         resnorm = true_resnorm;
      end
   end

   % Store relative residual
   resvec(niter) = resnorm;

   if ~exit_test
      u = rprec(vscr);
      rho1 = r'*u;
      % beta = r^T L^-T L^-1 r / rho_0
      if abs(rho0) <= 1e-20*abs(rho1)
         fprintf('Small rho0 %e\n',rho0)
         info=20;
         break
      end
      beta = rho1/rho0;
      rho0 = rho1;

      % q <-- u + beta q
      q = u + beta*q;
   end

   if mod(niter,10) == 0
      if verb
         fprintf('iter/res: %d %e\n',niter,resnorm);
      end
   end

end

if info == 0 && niter >= itmax && ~exit_test
   info = 1;
end

% Trim residual history
resvec = resvec(1:max(niter,1));

% Compute real relative residual
if exit_test
   relres = resnorm;
else
   relres = norm(rhs - Afun(pnew))/bnorm;
end

return
