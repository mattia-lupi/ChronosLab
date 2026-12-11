function smootherOp = smoother(A, symm_flag, param, verb)

if nargin < 4
   verb = 1;
end
amg_times;

% Mandatory parameters
nthread         = param.nthread;
nstep           = param.nstep;
step_size       = param.step_size;
epsilon         = param.epsilon;
method          = param.method;


% Init the outer smoother to void
smootherOp.left_out = [];
smootherOp.right_out = [];
smootherOp.is_posdef = false;

% Force use of non-symmetric FSAI if the problem is not symmetric
if ~symm_flag && ~strcmpi(method,'jacobi')
   method = 'afsai_nsy';
end

% If the matrix is diagonal jacobi inverts it perfectly so no need for fsai
if isdiag(A)
   method = 'jacobi';
end

switch lower(method)

    case 'afsai_sym'
        % Set-up AFSAI (afsai with mex-cpp code)
        [F, is_posdef] = afsai_cpp(A,nthread,nstep,step_size,epsilon);
        if ~is_posdef

            if verb
               warning('Matrix is nonpositive definite. Falling back to afsai_nsy.\n');
            end 
            
            % Fall back to non-symmetric AFSAI
            [FL,FU] = NSY_rfsai_cpp(nstep,step_size,epsilon,A,nthread);
            [omega, lambda] = compute_nsy_damping(FL, A, FU, verb);
            smootherOp.left = FL;
            smootherOp.right = FU;
            smootherOp.omega = omega;
            smootherOp.lambda = lambda;
        else
            smootherOp.is_posdef = true;
            % Correct NaN for very ill-conditioned problems
            irow = find(isnan(diag(F)));
            if ~isempty(irow)
               if verb
                  fprintf('WARNING: Correcting %d diagonals\n',numel(irow));
               end
               dA = diag(A);
               diag_corr = zeros(size(F, 1), 1);
               diag_corr(irow) = 1 ./ sqrt(dA(irow));
               F(irow, :) = 0;
               F = F + spdiags(diag_corr, 0, size(F, 1), size(F, 2));
            end
            % Compute damping parameter
            FAFT = @(x) F*(A*(F'*x));
            opts.issym = 1;
            opts.disp = verb;
            opts.tol = 5.e-4;
            [~,lambda,~] = eigs(FAFT,size(A,1),1,'la',opts);
            if verb
               fprintf('Max Lambda: %10.4f\n',lambda);
            end
            omega = min(1,1.9 / lambda);
            % Append the smoother
            smootherOp.left = F;
            smootherOp.right = F';
            smootherOp.omega = omega;
            smootherOp.lambda = lambda;
        end

    case 'afsai_nsy'
        if verb
           fprintf('Non-Symmetric AFSAI is used\n');
        end
        % Set-up AFSAI_NSY (afsai for nsy systems with mex-cpp code)
        [FL,FU] = NSY_rfsai_cpp(nstep,step_size,epsilon,A,nthread);
        % Compute damping parameter
        [omega, lambda] = compute_nsy_damping(FL, A, FU, verb);
        % Append the smoother
        smootherOp.left = FL;
        smootherOp.right = FU;
        smootherOp.omega = omega;
        smootherOp.lambda = lambda;

    case 'jacobi'
        d = full(diag(A));
        if any(d == 0)
            error('smoother:ZeroDiagonal', 'Jacobi smoother encountered zero diagonal entry.');
        end
        smootherOp.is_posdef = all(d > 0);
        nA = size(A, 1);
        s = sign(d);
        invSqrt = 1 ./ sqrt(abs(d));
        left = spdiags(s .* invSqrt, 0, nA, nA);
        right = spdiags(invSqrt, 0, nA, nA);

        if isdiag(A)
            lambda = 1;
            omega = 1;
        else
            FAFT = @(x) left * (A * (right * x));
            isSymSplit = symm_flag && all(s == s(1));
            [~, lambda, ~] = eigs(FAFT, nA, 1, 'lm', 'IsFunctionSymmetric', isSymSplit, ...
                                  'Tolerance', 1.e-2, 'Display', verb, 'FailureTreatment', 'keep');
            lambda = abs(lambda);
            if verb
                fprintf('Max Lambda: %10.4f\n', lambda);
            end
            omega = min(1, 1.9 / lambda);
        end

        % Append the smoother
        smootherOp.left = left;
        smootherOp.right = right;
        smootherOp.omega = omega;
        smootherOp.lambda = lambda;

    otherwise
        error('Not existing method');

end

return
end

function [omega, lambda] = compute_nsy_damping(FL, A, FU, verb)
FAFT = @(x) FL * (A * (FU * x));
[~, lambda_raw] = eigs(FAFT, size(A, 1), 1, 'lm', ...
    'IsFunctionSymmetric', false, 'Tolerance', 5.e-4, ...
    'FailureTreatment', 'keep');

if ~isfinite(lambda_raw) || abs(lambda_raw) == 0
    error('smoother:InvalidEigenvalue', ...
        'NSY aFSAI damping failed: eigs returned non-finite or zero eigenvalue.');
end

lambda = abs(lambda_raw);
if real(lambda_raw) <= 0
    if verb
        warning('smoother:NonPositiveRealEigenvalue', ...
            'Dominant eigenvalue of FL*A*FU has non-positive real part (%.4g %+.4gi).', ...
            real(lambda_raw), imag(lambda_raw));
    end
    omega = min(1, 1.9 / lambda);
else
    omega = min(1, 1.9 * real(lambda_raw) / (lambda * lambda));
end

if verb
    fprintf('Max Lambda: %10.4f\n', lambda);
end
end
