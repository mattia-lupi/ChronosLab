function [niter, lambda, X, resnorm_vec, resnorm_hist, flag] = block_arnoldi(...
    A, V0, itmax, tol, largest_flag, verb, ritz_freq, harmonic_flag)
%BLOCK_ARNOLDI Thick-restarted Block Krylov-Schur eigensolver.
%   [niter, lambda, X, resnorm_vec, resnorm_hist, flag] = block_arnoldi(A, V0, itmax)
%   computes an approximate real orthonormal invariant subspace basis X and
%   associated Ritz values lambda of A (matrix or block function handle)
%   using Block Arnoldi with CGS2 reorthogonalization and real Schur
%   reordering so complex conjugate eigenpairs are never split.
%
%   Inputs:
%     A             - n x n matrix or function handle @(X) returning A*X
%     V0            - n x r real starting block (r >= 1)
%     itmax         - maximum number of block Arnoldi iterations
%     tol           - relative residual tolerance (default 1e-6)
%     largest_flag  - true for largest |lambda|, false for smallest (default false)
%     verb          - true to print convergence progress (default false)
%     ritz_freq     - frequency of Schur/convergence checks (default 5)
%     harmonic_flag - true for harmonic Krylov-Schur around 0 when ~largest_flag (default false)
%
%   Outputs:
%     niter        - number of iterations performed
%     lambda       - k_eff x 1 Ritz values (r, or r+1 if a conjugate pair sits on boundary)
%     X            - n x k_eff real orthonormal basis of the invariant subspace
%     resnorm_vec  - k_eff x 1 relative Arnoldi residual norms
%     resnorm_hist - niter x r history of relative residual norms
%     flag         - 0 if converged (or exact breakdown), 1 otherwise

    if nargin < 4 || isempty(tol), tol = 1e-6; end
    if nargin < 5 || isempty(largest_flag), largest_flag = false; end
    if nargin < 6 || isempty(verb), verb = false; end
    if nargin < 7 || isempty(ritz_freq), ritz_freq = 5; end
    if nargin < 8 || isempty(harmonic_flag), harmonic_flag = false; end

    if isempty(V0) || ~isreal(V0)
        error('block_arnoldi:InvalidV0', 'V0 must be a non-empty real matrix.');
    end
    if itmax < 1 || ritz_freq < 1
        error('block_arnoldi:InvalidParams', 'itmax and ritz_freq must be >= 1.');
    end

    [n, r] = size(V0);
    if isa(A, 'function_handle')
        applyA = A;
    else
        if size(A, 1) ~= n || size(A, 2) ~= n
            error('block_arnoldi:DimensionMismatch', 'Matrix A must be square of size size(V0, 1).');
        end
        applyA = @(x) A * x;
    end

    % Direct real Schur solve when the full space is at most twice the block size
    if n <= 2 * r
        B_dense = applyA(eye(n));
        [Us, Ts] = schur(B_dense, 'real');
        k_req = min(r, n);
        sub = diag(Ts, -1) ~= 0;
        [sel, k_eff] = select_blocks(ordeig(Ts), sub, k_req, largest_flag);
        [Uo, To] = ordschur(Us, Ts, sel);
        lambda = sort_eig_values(eig(To(1:k_eff, 1:k_eff)), largest_flag);
        X = Uo(:, 1:k_eff);
        niter = 1;
        resnorm_vec = zeros(k_eff, 1);
        resnorm_hist = zeros(1, k_req);
        flag = 0;
        return;
    end

    use_harmonic = harmonic_flag && ~largest_flag;
    m_cap = max(4 * r, 120);
    if n <= min(itmax * r, m_cap)
        restarting = false;
        max_steps = min(itmax, floor(n / r));
        m_max = max_steps * r;
    else
        restarting = itmax * r > m_cap;
        max_steps = itmax;
        m_max = min(itmax * r, m_cap);
    end

    V = zeros(n, m_max + r);
    H = zeros(m_max + r, m_max);
    V(:, 1:r) = orthonormalize_initial(V0);

    resnorm_hist = zeros(max_steps, r);
    flag = 1;
    niter = 0;
    k_start = 1;
    curr = r;
    U1 = eye(r);
    lam = zeros(r, 1);
    resnorm_vec = inf(r, 1);

    for it = 1:max_steps
        niter = it;
        idx = k_start : k_start + r - 1;
        curr = k_start + r - 1;

        W = applyA(V(:, idx));
        norm_W0 = norm(W, 'fro');

        % Two-pass Classical Gram-Schmidt (CGS2) via BLAS-3 GEMMs
        Vall = V(:, 1:curr);
        H1 = Vall' * W;
        W = W - Vall * H1;
        H2 = Vall' * W;
        W = W - Vall * H2;
        H(1:curr, idx) = H1 + H2;

        [Vnext, Hnext, full_breakdown, space_exhausted] = orthonormalize_step(W, Vall, norm_W0, curr, n, r);
        H(curr + 1 : curr + r, idx) = Hnext;
        if ~full_breakdown && ~space_exhausted
            V(:, curr + 1 : curr + r) = Vnext;
        end

        need_restart = restarting && (curr + r > m_max) && (it < max_steps) && ~full_breakdown && ~space_exhausted;
        do_check = (mod(it, ritz_freq) == 0) || (it == max_steps) || full_breakdown || space_exhausted || need_restart;

        if do_check
            if use_harmonic
                Hbar = H(1:curr + r, 1:curr);
                [Qfull, Rfull] = qr(Hbar);
                Qh = Qfull(:, 1:curr);
                Rh = Rfull(1:curr, 1:curr);
                [AA, BB, Qz, Zh] = qz(Rh, Qh(1:curr, :)', 'real');
                e = ordeig(AA, BB);
                sub = diag(AA, -1) ~= 0 | diag(BB, -1) ~= 0;
                [sel, k_eff, perm] = select_blocks(e, sub, r, false);
                [AAo, BBo, ~, Zo] = ordqz(AA, BB, Qz, Zh, sel);

                U1 = Zo(:, 1:k_eff);
                [Y11, D11] = eig(AAo(1:k_eff, 1:k_eff), BBo(1:k_eff, 1:k_eff));
                for j = 1:k_eff
                    Y11(:, j) = Y11(:, j) / norm(Y11(:, j));
                end
                [lam, lperm] = sort_eig_values(diag(D11), false);
                Y11 = Y11(:, lperm);

                UY = U1 * Y11;
                res_abs = vecnorm(Hbar * UY - [UY; zeros(r, k_eff)] * diag(lam), 2, 1)';
            else
                Hm = H(1:curr, 1:curr);
                [Us, Ts] = schur(Hm, 'real');
                e = ordeig(Ts);
                sub = diag(Ts, -1) ~= 0;
                [sel, k_eff, perm] = select_blocks(e, sub, r, largest_flag);
                [Uo, To] = ordschur(Us, Ts, sel);

                U1 = Uo(:, 1:k_eff);
                T11 = To(1:k_eff, 1:k_eff);
                [Y11, D11] = eig(T11);
                [lam, lperm] = sort_eig_values(diag(D11), largest_flag);
                Y11 = Y11(:, lperm);

                U1_last = U1(curr - r + 1 : curr, :);
                res_abs = vecnorm(Hnext * (U1_last * Y11), 2, 1)';
            end

            scale = max([abs(e(isfinite(e))); eps]);
            resnorm_vec = res_abs / scale;
            resnorm_hist(it, :) = resnorm_vec(1:r)';

            converged = max(resnorm_vec) <= tol || full_breakdown;
            if verb && (it == 1 || mod(it, 10) == 0 || converged || it == max_steps || space_exhausted)
                fprintf('Block Arnoldi iter %4d | max rel res: %11.3e\n', it, max(resnorm_vec));
            end

            if converged
                flag = 0;
                break;
            end
            if space_exhausted
                break;
            end
        elseif it > 1
            resnorm_hist(it, :) = resnorm_hist(it - 1, :);
        end

        if need_restart
            % Thick Krylov-Schur restart retaining roughly half the subspace
            k_keep_target = min(max(floor(m_max / 2), 2 * r), m_max - 2 * r);
            sel_k = close_schur_selection(sub, perm(1:k_keep_target));
            k_keep = sum(sel_k);

            if use_harmonic
                [~, ~, ~, Zk_all] = ordqz(AA, BB, Qz, Zh, sel_k);
                Zk = Zk_all(:, 1:k_keep);
                U_null = Qfull(:, curr + 1 : curr + r);
                Zk_pad = [Zk; zeros(r, k_keep)];
                U_null = U_null - Zk_pad * (Zk' * U_null(1:curr, :));
                U_null = U_null - Zk_pad * (Zk' * U_null(1:curr, :));
                [U_perp, ~] = qr(U_null, 0);

                HZ = Hbar * Zk;
                H_top = Zk' * HZ(1:curr, :);
                H_bot = U_perp' * HZ;

                V_all = V(:, 1:curr + r);
                V(:, 1:k_keep) = V_all(:, 1:curr) * Zk;
                V(:, k_keep + 1 : k_keep + r) = V_all * U_perp;

                H(:, :) = 0;
                H(1:k_keep, 1:k_keep) = H_top;
                H(k_keep + 1 : k_keep + r, 1:k_keep) = H_bot;
            else
                [Uk, Tk] = ordschur(Us, Ts, sel_k);
                B_res = Hnext * Uk(curr - r + 1 : curr, 1:k_keep);
                V(:, 1:k_keep) = V(:, 1:curr) * Uk(:, 1:k_keep);
                V(:, k_keep + 1 : k_keep + r) = Vnext;

                H(:, :) = 0;
                H(1:k_keep, 1:k_keep) = Tk(1:k_keep, 1:k_keep);
                H(k_keep + 1 : k_keep + r, 1:k_keep) = B_res;
            end
            k_start = k_keep + 1;
        else
            k_start = curr + 1;
        end
    end

    X = V(:, 1:curr) * U1;
    lambda = lam;
    resnorm_hist = resnorm_hist(1:niter, :);
end

function Q = orthonormalize_initial(V0)
    [n, r] = size(V0);
    norm_V0 = norm(V0, 'fro');
    if norm_V0 > 0
        [Q, R] = qr(V0, 0);
        d = abs(diag(R));
        if max(d) > 1e-13 * norm_V0 && min(d) > 1e-12 * max(d)
            return;
        end
        [Uw, Sw, ~] = svd(V0, 'econ');
        s = diag(Sw);
        q = sum(s > 1e-13 * norm_V0);
        Q1 = Uw(:, 1:q);
    else
        q = 0;
        Q1 = zeros(n, 0);
    end
    Q2 = complete_orthonormal_basis(Q1, r - q, n);
    Q = [Q1, Q2];
end

function [Vnext, Hnext, full_breakdown, space_exhausted] = orthonormalize_step(W, Vall, norm_W0, curr, n, r)
    full_breakdown = false;
    space_exhausted = false;

    if norm_W0 > 0
        [Vnext, Hnext] = qr(W, 0);
        d = abs(diag(Hnext));
        if max(d) > 1e-13 * norm_W0 && min(d) > 1e-12 * max(d)
            return;
        end
    end

    [Uw, Sw, Vw] = svd(W, 'econ');
    s = diag(Sw);
    q = sum(s > 1e-13 * max(norm_W0, eps));

    if q == 0
        Vnext = zeros(n, r);
        Hnext = zeros(r, r);
        full_breakdown = true;
        return;
    end

    Q1 = Uw(:, 1:q);
    R1 = diag(s(1:q)) * Vw(:, 1:q)';
    Hnext = [R1; zeros(r - q, r)];

    if curr + r > n
        Vnext = zeros(n, r);
        space_exhausted = true;
        return;
    end

    Q2 = complete_orthonormal_basis([Vall, Q1], r - q, n);
    Vnext = [Q1, Q2];
end

function Q2 = complete_orthonormal_basis(Q_exist, need, n)
    if size(Q_exist, 2) + need > n
        error('block_arnoldi:SpaceExhausted', ...
            'Cannot complete %d orthogonal columns in dimension %d.', need, n);
    end
    Q2 = zeros(n, need);
    filled = 0;
    while filled < need
        rem_cols = need - filled;
        Z = randn(n, rem_cols);
        Q_prev = [Q_exist, Q2(:, 1:filled)];
        if ~isempty(Q_prev)
            Z = Z - Q_prev * (Q_prev' * Z);
            Z = Z - Q_prev * (Q_prev' * Z);
        end
        [Uz, Sz, ~] = svd(Z, 'econ');
        s = diag(Sz);
        keep = find(s > 1e-12 * max([s; 1]));
        take = min(numel(keep), rem_cols);
        Q2(:, filled + 1 : filled + take) = Uz(:, keep(1:take));
        filled = filled + take;
    end
end

function [sel, k_eff, perm] = select_blocks(e, sub, k_req, largest_flag)
    if largest_flag
        [~, perm] = sort(abs(e), 'descend');
    else
        [~, perm] = sort(abs(e), 'ascend');
    end
    k_pick = min(k_req, numel(e));
    sel = close_schur_selection(sub, perm(1:k_pick));
    k_eff = sum(sel);
end

function sel = close_schur_selection(sub, indices)
    m = numel(sub) + 1;
    sel = false(m, 1);
    sel(indices) = true;
    % Keep every 2x2 real Schur block intact so conjugate pairs are never split
    for i = 1:m - 1
        if sub(i) && (sel(i) || sel(i + 1))
            sel(i) = true;
            sel(i + 1) = true;
        end
    end
end

function [lam, lperm] = sort_eig_values(lam_in, largest_flag)
    if largest_flag
        [~, lperm] = sort(abs(lam_in), 'descend');
    else
        [~, lperm] = sort(abs(lam_in), 'ascend');
    end
    lam = lam_in(lperm);
end
