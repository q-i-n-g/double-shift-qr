function run_exp_qr_schur()
% Run experiments for your QR_nonsymmetric(A) implementation.
% It generates 5 PDF figures under ./figures and saves results.mat and summary.csv
%
% Your QR function signature:
%   [iters, T, Q, L] = QR_nonsymmetric(A)
% where T is quasi-upper-triangular (real Schur form), Q is orthogonal.

clc; close all;

% -------------------------
% Config
% -------------------------
rng(42);                                % reproducible
sizes  = [5, 50, 500, 1000];            % same as report
trials = 10;                            % reduce if 1000 is slow (e.g., 5)
use_randi = false;                      % true -> randi([1,1000]); false -> randn

outdir = fullfile(pwd, "figures");
if ~exist(outdir, "dir"), mkdir(outdir); end

% -------------------------
% Storage: trials x numSizes
% -------------------------
numN = numel(sizes);
E_fwd  = nan(trials, numN);  % ||B - Q'*T*Q||_F / ||B||_F  (note your Q satisfies T=Q*B*Q'? see below)
E_orth = nan(trials, numN);  % ||Q*Q' - I||_F or ||Q'*Q - I||_F
E_eig  = nan(trials, numN);  % eigenvalue relative error
Time   = nan(trials, numN);  % runtime
Iters  = nan(trials, numN);  % iteration count from your function

fprintf("Running QR Schur experiments...\n");
for j = 1:numN
    n = sizes(j);
    fprintf("  n=%d\n", n);

    for t = 1:trials
        % sample matrix
        if use_randi
            B = randi([1,1000], n, n);
        else
            B = randn(n, n);
        end

        % run your QR schur
        tic;
        [iters, T, Q, L] = QR_nonsymmetric(B);
        elapsed = toc;

        % Your decomposition in report: B = Q' * T * Q (or equivalently T = Q*B*Q')
        % From your code: Q is accumulated as P*Q; that is consistent with T = Q*B*Q'
        % so reconstruction: B_hat = Q' * T * Q
        B_hat = Q' * T * Q;

        % metrics
        E_fwd(t,j)  = norm(B - B_hat, "fro") / norm(B, "fro");
        E_orth(t,j) = norm(Q*Q' - eye(n), "fro");         % orthogonality

        % eigenvalues: build from T blocks (more reliable than your partially-filled L)
        lam_hat = eig_from_real_schur(T);
        lam_true = eig(B);
        E_eig(t,j) = rel_eig_error(lam_hat, lam_true);

        Time(t,j)  = elapsed;
        Iters(t,j) = iters;

        fprintf("    trial %d/%d: iters=%d, fwd=%.2e, orth=%.2e, eig=%.2e, time=%.3fs\n", ...
            t, trials, iters, E_fwd(t,j), E_orth(t,j), E_eig(t,j), elapsed);
    end
end

% -------------------------
% Aggregate stats (median + IQR)
% -------------------------
stats = struct();
stats.sizes = sizes;
stats.trials = trials;

stats.fwd_med  = median(E_fwd, 1, "omitnan");
stats.orth_med = median(E_orth,1, "omitnan");
stats.eig_med  = median(E_eig, 1, "omitnan");
stats.time_med = median(Time,  1, "omitnan");
stats.iters_med= median(Iters, 1, "omitnan");

save(fullfile(outdir, "results.mat"), "E_fwd","E_orth","E_eig","Time","Iters","stats");

% -------------------------
% Plot (median line + IQR band)
% -------------------------
make_plot_band(sizes, E_fwd,  "Forward error  ||B - Q^T T Q||_F / ||B||_F", ...
    fullfile(outdir, "forward_error.pdf"), true);

make_plot_band(sizes, E_orth, "Orthogonality error  ||QQ^T - I||_F", ...
    fullfile(outdir, "orthogonality_error.pdf"), true);

make_plot_band(sizes, E_eig,  "Eigenvalue relative error vs eig()", ...
    fullfile(outdir, "eig_rel_error.pdf"), true);

make_plot_band(sizes, Time,   "Runtime (seconds)", ...
    fullfile(outdir, "runtime.pdf"), false);

make_plot_band(sizes, Iters,  "QR outer-iteration count", ...
    fullfile(outdir, "double_shift_iters.pdf"), false);

% -------------------------
% Write summary CSV
% -------------------------
Tsum = table( ...
    sizes(:), ...
    stats.fwd_med(:), ...
    stats.orth_med(:), ...
    stats.eig_med(:), ...
    stats.time_med(:), ...
    stats.iters_med(:), ...
    'VariableNames', {'n','fwd_med','orth_med','eig_med','time_med','iters_med'} );

writetable(Tsum, fullfile(outdir, "summary_table.csv"));
disp("Saved: figures/summary_table.csv");
fprintf("All figures saved to: %s\n", outdir);

end

% =============== helpers ===============

function make_plot_band(sizes, X, ylab, outpath, logy)
% X: trials x numN
med = median(X, 1, "omitnan");
q1  = quantile(X, 0.25, 1);
q3  = quantile(X, 0.75, 1);

fig = figure("Visible","off"); hold on;

xs = sizes(:)';
fill([xs fliplr(xs)], [q1 fliplr(q3)], [0.8 0.8 0.8], ...
    "EdgeColor","none", "FaceAlpha",0.4);

plot(sizes, med, "-o", "LineWidth", 1.5);

grid on;
xlabel("Matrix dimension n");
ylabel(ylab);
title(ylab, "Interpreter","none");

set(gca, "XScale","log");
if logy
    set(gca, "YScale","log");
end

exportgraphics(fig, outpath, "ContentType","vector");
close(fig);
fprintf("Saved figure: %s\n", outpath);
end

function e = rel_eig_error(lam_hat, lam_true)
lam_hat  = lam_hat(:);
lam_true = lam_true(:);

A = [real(lam_hat),  imag(lam_hat)];
B = [real(lam_true), imag(lam_true)];
[~, ia] = sortrows(A, [1 2]);
[~, ib] = sortrows(B, [1 2]);

lam_hat_s  = lam_hat(ia);
lam_true_s = lam_true(ib);

num = norm(lam_hat_s - lam_true_s, 2);
den = norm(lam_true_s, 2);
if den == 0, e = num; else, e = num/den; end
end

function lam = eig_from_real_schur(T)
% Extract eigenvalues from a real Schur form (quasi-upper triangular)
n = size(T,1);
lam = [];
i = 1;
while i <= n
    if i < n && abs(T(i+1,i)) > 0  % a 2x2 block
        B = T(i:i+1, i:i+1);
        lam = [lam; eig(B)]; %#ok<AGROW>
        i = i + 2;
    else
        lam = [lam; T(i,i)]; %#ok<AGROW>
        i = i + 1;
    end
end
end
