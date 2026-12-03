function [M,T_setup,A11_aug] = computeRACP(A,TV0,param,verb)

DEBUG = false;
simple_flag = false;
treatBC = false;
itmax_ruiz = 0;
tol_ruiz = 1e-5;

if nargin < 4
   verb = 1;
end

global DEBINFO;
% PARTE GENERALE
DEBINFO.flag = true;
DEBINFO.flag = false;
% PARTE PER LA PROLONGATION
DEBINFO.prol = [];
% STAMPARE SI/NO
DEBINFO.prol.prt_flag = false;
% UNITA DI STAMPA
DEBINFO.prol.ofile = 0;
% STAMPA NUMERO DI ITERAZIONI NEL CALCOLO PROL
DEBINFO.prol.it_print = false;
% STAMPA LISTA VICINI NEL CALCOLO PROL
DEBINFO.prol.neigh_print = false;

% PARTE PER IL COARSENING
DEBINFO.coarsen = [];
% STAMPARE SI/NO
DEBINFO.coarsen.draw_dist = false;

% Set the symmetry flag
sym_flag = param.symm;

% Split the matrix in 4 blocks

nn = size(A,1);
n11 = size(TV0,1);
n22 = nn - n11;

% Treat BC in A11
tic;
if treatBC
   A11 = A(1:n11,1:n11);
   A12 = A(1:n11,n11+1:end);
   A21 = A(n11+1:end,1:n11);
   A22 = A(n11+1:end,n11+1:end);

   % Identify target indices
   D = sum(spones(A11));
   ind_dir_dof = find(D==1);
   ind_col_rem = find(sum(spones(A12))==1);
   [ind_dir_lag,~,~] = find(A12(:,ind_col_rem));
   ind_dir = union(ind_dir_dof,ind_dir_lag);
   
   % Native Column Zeroing 
   A11(:, ind_dir) = 0;
   A21(:, ind_dir) = 0;
   
   % A11 Row Zeroing
   A11 = A11.';
   A11(:, ind_dir) = 0;
   A11 = A11.';
   
   % Coupling Matrix Resolution
   if sym_flag == 1
       % Symmetry Exploit: A21 columns are already zeroed. 
       % Transposing it perfectly zeros the corresponding rows for A12.
       A12 = A21.';
   else
       % Independent execution for non-symmetric systems
       A12 = A12.';
       A12(:, ind_dir) = 0;
       A12 = A12.';
   end
   
   % Diagonal Restoration
   fac = max(D);
   D_diag = zeros(n11, 1);
   D_diag(ind_dir, 1) = fac;
   A11 = A11 + spdiags(D_diag, 0, n11, n11);

   A_orig = [A11 A12; A21 A22];
else
   A_orig = A;
end
time = toc;
% fprintf('Tempo BC %f\n',time);

% Apply Ruiz to the entire matrix
tic;
[A_r,D_scal] = ruiz_symmetric(A_orig,itmax_ruiz,tol_ruiz);
A11_scaled = A_r(1:n11,1:n11);
A12_scaled = A_r(1:n11,n11+1:end);
A21_scaled = A_r(n11+1:end,1:n11);
A22_scaled = A_r(n11+1:end,n11+1:end);
D_11 = full(diag(D_scal(1:n11,1:n11)));
TV0 = TV0 ./ D_11;
time = toc;
% fprintf('Tempo scal %f\n',time);

if DEBUG
   print_SpMat('SCALED_K',A11_scaled);
   print_SpMat('SCALED_B',A12_scaled);
   print_SpMat('SCALED_C',A22_scaled);
end

%-----------------------------------------------------------------------------------------

GLOBAL = false;
gamma = 1.0;

if GLOBAL

   % Compute global augmentation

   lmax_glo = eigs(A11_scaled,1,'lm','Display',1,'Tolerance',1.e-5,...
                  'MaxIterations',20,'FailureTreatment','keep');
   fprintf('Eigmax_glo: %15.6e\n',lmax_glo);

   ADD_scaled = A12_scaled*A21_scaled;
   if DEBUG
      print_SpMat('ADD_SCALED',ADD_scaled);
   end
   D = full(diag(ADD_scaled));
   D = D(D>0);
   gmean_ADD_s = geomean(D);
   fprintf('gmean_ADD_s: %15.6e\n',gmean_ADD_s);

   ind = find(full(diag(ADD_scaled)) > 0);
   X = A11_scaled(ind,ind);
   fprintf('Gloabl Augmentation factor: %e\n',lmax_glo/gmean_ADD_s);

   inv_D22 = gamma*(lmax_glo/gmean_ADD_s)*speye(n22);

   param.symm = sym_flag;
   A11_aug = A11_scaled + A12_scaled*inv_D22*A21_scaled; A11_aug = 0.5*(A11_aug+A11_aug');

else

   % Compute local augmentation
   D_11 = full(diag(A11_scaled));
   mean_diag_A = mean(D_11);

   % Rank-1 matrix BB = bb_12 * bb_21' has a single nonzero eigenvalue equal to bb_21' * bb_12
   m_b = full(sum(A12_scaled .* A21_scaled', 1))';

   % Extract union support of (A12_scaled, A21_scaled') in CSC column order
   [r12, c12] = find(spones(A12_scaled) + spones(A21_scaled'));
   counts = accumarray(c12, 1, [n22, 1]);

   if simple_flag
      m_a = accumarray(c12, D_11(r12), [n22, 1], @max, 0);
   else
      % Remap coupled DOF indices to compact 1..MR indices in A11_sub
      [uR, ~, r12_loc] = unique(r12);
      A11_sub = A11_scaled(uR, uR);
      MR = size(A11_sub, 1);

      % Group columns by support size p so each group forms a p x p x ncols tensor
      m_a = zeros(n22, 1);
      starts = cumsum([1; counts(1:end-1)]);
      [uSizes, ~, sizeGrp] = unique(counts);
      for g = 1:numel(uSizes)
         p = uSizes(g);
         if p == 0
            continue;
         end
         cols = find(sizeGrp == g);
         ncols = numel(cols);

         % Build p x ncols local indices in A11_sub using CSC column start offsets
         idx = reshape(r12_loc(starts(cols)' + (0:p-1)'), p, ncols);

         % Gather all ncols p x p submatrices via column-major linear indexing
         linIdx = reshape(idx, p, 1, ncols) + (reshape(idx, 1, p, ncols) - 1) * MR;
         pages = reshape(full(A11_sub(linIdx(:))), p, p, ncols);

         % Batch eigenvalue computation across all pages of size p
         if p == 1
            m_a(cols) = pages(:);
         else
            eigs_g = reshape(pageeig(pages), p, ncols);
            m_a(cols) = max(eigs_g, [], 1)';
         end
      end
   end

   if DEBUG
      m_a_sav = m_a;
   end
   m_a(counts > 0 & m_a == 0) = mean_diag_A;

   aug = zeros(n22, 1);
   nz = m_a ~= 0;
   aug(nz) = m_b(nz) ./ m_a(nz);

   if DEBUG
      AUG_FILE = fopen('AUG_FACT','w');
      active = find(counts > 0);
      for idx_dbg = active'
         fprintf(AUG_FILE,'%15.6e %15.6e %15.6e %15.6e\n', ...
            m_a(idx_dbg), m_b(idx_dbg), m_a(idx_dbg) / m_b(idx_dbg), m_a_sav(idx_dbg));
      end
      fclose(AUG_FILE);
   end

   % Strip negligible imaginary roundoff from eig; error on genuinely complex augmentation
   iscomplex = imag(aug) ~= 0;
   if any(iscomplex)
      compAug = aug(iscomplex);
      if norm(imag(compAug) ./ real(compAug), 'inf') > 100 * eps
         error('Coumplex found in local augmentation')
      end
      aug = real(aug);
   end

   % Invert augmented A22 diagonal directly without forming sparse matrix inverse
   param.symm = sym_flag;
   inv_d22 = -1 ./ (full(diag(A22_scaled)) - gamma * aug);
   inv_D22 = spdiags(inv_d22, 0, n22, n22);
   ADD = (A12_scaled .* inv_d22') * A21_scaled;

   % Symmetrise strongly if the matrix is supposed to be symmetric
   if sym_flag == 1
      ADD = 0.5*(ADD+ADD');
   end
   A11_aug = A11_scaled+ADD;

end

% Compute reverse augmented peconditioner
time_start = tic;
AMG_prec = cpt_aspAMG(param,A11_aug,TV0,verb);
T_setup = toc(time_start);

M = @(x) apply_RevAug(AMG_prec,A11_aug,A12_scaled,A21_scaled,inv_D22,x);

end
