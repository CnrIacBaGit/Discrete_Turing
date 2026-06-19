function out = gm_IES_green_coverage_figures(user_params)
% =========================================================================
%  PAPER REPRODUCIBILITY SCRIPT  --  FIGURE 10
%
%  Monti, Diele, Marangi,
%  "Matrix-oriented splitting methods for discrete Turing instability in
%   the Gierer-Meinhardt model" (preprint, 2026).
%  Code: https://github.com/CnrIacBaGit/discrete_Turing
%
%  WHAT THIS FILE PRODUCES
%  -----------------------
%  The IE-S GREEN-COVERAGE curves of Section 7.4 (Figure 10):
%    panel (a) Example 1 (neighbourhood of the Turing-stable benchmark),
%    panel (b) Example 2 (continuous Turing regime),
%  each curve G^S(ht) for the five IE-S families, ht in [1e-2, 0.5],
%  x-axis REVERSED (large ht left, small ht right).
%
%  BENCHMARK PARAMETERS (Eqs. 4.12-4.13)
%    Example 1 ('imex_spurious') : Du=1, Dv=12,  gamma=10, c=0.4
%    Example 2 ('iease_spurious'): Du=1, Dv=160, gamma=5,  c=1.0
%
% -------------------------------------------------------------------------

    if nargin < 1
        user_params = struct();
    end

    if isfield(user_params,'benchmarks_to_run')
        benchmarks = user_params.benchmarks_to_run;
        user_params = rmfield(user_params,'benchmarks_to_run');
    elseif isfield(user_params,'benchmark')
        if strcmpi(char(string(user_params.benchmark)),'both')
            benchmarks = {'imex_spurious','iease_spurious'};
        else
            benchmarks = {char(user_params.benchmark)};
        end
        user_params = rmfield(user_params,'benchmark');
    else
        benchmarks = {'imex_spurious','iease_spurious'};
    end

    out = struct();
    out.benchmarks = benchmarks;

    fprintf('\n============================================================\n');
    fprintf('IE--S green-coverage figures only: %d benchmark(s)\n', numel(benchmarks));
    fprintf('============================================================\n');

    for k = 1:numel(benchmarks)
        params_k = user_params;
        params_k.benchmark = char(benchmarks{k});

        fprintf('\n--- Benchmark %d/%d: %s ---\n', k, numel(benchmarks), params_k.benchmark);
        out.(matlab.lang.makeValidName(params_k.benchmark)) = run_one_green_coverage_benchmark(params_k);
    end

    fprintf('\nCompleted IE--S green-coverage figure generation.\n');
end

% ========================================================================
function out = run_one_green_coverage_benchmark(user_params)

    p = default_parameters();
    p = merge_structs(p, user_params);
    p = refresh_benchmark_parameters(p);
    p.output_dir = normalize_output_dir(p.output_dir);
    ensure_output_dir(p.output_dir);

    [methods, method_labels] = IES_methods_and_labels();

    a_vals = p.a_vals(:).';
    b_vals = p.b_vals(:);
    [Agrid, Bgrid] = meshgrid(a_vals, b_vals);

    [stable_kinetic_mask, continuous_mask] = ...
        build_continuous_masks_gm(Agrid, Bgrid, p.Du, p.Dv, p.c, p.gamma); %#ok<ASGLU>

    cont_area = nnz(continuous_mask);
    if cont_area == 0
        warning('The sampled window for %s contains no continuous Turing points.', p.benchmark);
    end

    Nx = p.Nx;
    Ny = p.Ny;
    h  = p.lx/(Nx + 1);

    n_methods = numel(methods);
    n_ht = numel(p.ht_list);
    G = nan(n_methods, n_ht);

    fprintf('Grid: Nx = %d, Ny = %d, h = %.6g\n', Nx, Ny, h);
    fprintf('Parameter window: a in [%.4g, %.4g], b in [%.4g, %.4g]\n', ...
        min(a_vals), max(a_vals), min(b_vals), max(b_vals));
    fprintf('Continuous Turing fraction = %.4f\n', cont_area/numel(continuous_mask));

    for im = 1:n_methods
        method = methods{im};
        fprintf('  Computing %s\n', method_display_label(method));

        for jt = 1:n_ht
            ht = p.ht_list(jt);

            % IE--S algebraic test: homogeneous stability + discrete Turing
            % obtained from the implicit-diffusion sigma = +/-1 quadratics.
            alg = IE_algebraic_turing_mask_gm(method, ht, Agrid, Bgrid, ...
                p.c, p.gamma, p.Du, p.Dv);

            disc_turing = alg.discrete_turing & alg.homogeneous_stable;

            if cont_area > 0
                G(im,jt) = nnz(continuous_mask & disc_turing) / cont_area;
            end
        end
    end

    out = struct();
    out.params = p;
    out.methods = methods;
    out.method_labels = method_labels;
    out.ht_list = p.ht_list;
    out.G = G;
    out.a_vals = a_vals;
    out.b_vals = b_vals;
    out.continuous_mask = continuous_mask;
    out.stable_kinetic_mask = stable_kinetic_mask;
    out.h = h;
    out.Nx = Nx;
    out.Ny = Ny;

    out.figure = make_green_coverage_figure_IES(out);
end

% ========================================================================
function p = default_parameters()
    p = struct();

    p.benchmark = 'both';

    % Fixed spatial mesh h approximately 0.1.
    p.target_h = 0.1;
    p.Nx = [];
    p.Ny = [];

    % Same h_t interval used for green coverage in the paper.
    p.ht_list = sort(logspace(log10(1e-2), log10(0.5), 28), 'descend');

    % Exports.
    p.output_dir = fullfile(local_code_dir(),'Figures_gm');
    p.file_prefix = 'gm_IES_green_coverage';

    % Plot style.
    p.export_fig = true;
    p.export_png = true;
end

% ========================================================================
function p = refresh_benchmark_parameters(p)

    switch lower(char(string(p.benchmark)))
        case 'imex_spurious'
            % Example 1.
            p.lx = 20.0;
            p.ly = 20.0;
            p.Du = 1.0;
            p.Dv = 12.0;
            p.c = 0.4;
            p.gamma = 10.0;
            p.a0 = 2.0;
            p.b0 = 0.15;
            p.region_xlim = [0.001, 2.20];
            p.region_ylim = [0.05, 0.60];
            p.a_vals = linspace(p.region_xlim(1), p.region_xlim(2), 201);
            p.b_vals = linspace(p.region_ylim(1), p.region_ylim(2), 201);
            p.file_prefix = 'gm_IE_only_imex_spurious';

        case 'iease_spurious'
            % Example 2.
            p.lx = 15.0;
            p.ly = 15.0;
            p.Du = 1.0;
            p.Dv = 160.0;
            p.c = 1.0;
            p.gamma = 5.0;
            p.a0 = 0.6933;
            p.b0 = 2.0;
            p.a_halfwidth = 0.60;
            p.b_halfwidth = 1.00;
            p.region_xlim = [0.25, 1.45];
            p.region_ylim = [0.90, 2.80];
            p.a_vals = linspace(max(1e-6, p.a0 - p.a_halfwidth), p.a0 + p.a_halfwidth, 161);
            p.b_vals = linspace(max(1e-6, p.b0 - p.b_halfwidth), p.b0 + p.b_halfwidth, 161);
            p.file_prefix = 'gm_IE_only_iease_spurious';

        otherwise
            error('Unknown benchmark "%s". Use ''imex_spurious'', ''iease_spurious'', or ''both''.', p.benchmark);
    end

    if isempty(p.Nx)
        p.Nx = round(p.lx/p.target_h) - 1;
    end
    if isempty(p.Ny)
        p.Ny = round(p.ly/p.target_h) - 1;
    end
end

% ========================================================================
function [methods, labels] = IES_methods_and_labels()
    methods = {'IE-EE','IE-SE','IE-EVSE','IE-ASE','IE-EVASE'};
    labels  = {'IE--EE (IMEX)','IE--SE/PE','IE--EVSE/EVPE','IE--ASE/APE','IE--EVASE/EVAPE'};
end

% ========================================================================
% --- CONTINUOUS Turing region C used in the denominator of G^S (Eq. 7.8) -
% Kinetic stability (theta>0) and continuous Turing onset (tau>0) from the
% Gierer-Meinhardt Hopf and Turing thresholds.
function [stable_mask, continuous_mask] = build_continuous_masks_gm(A, B, Du, Dv, c, gamma) %#ok<INUSD>
    % Gierer--Meinhardt continuous stability and Turing threshold.
    a_hopf = B .* (c - B) ./ (B + c);
    theta = A - a_hopf;  % theta > 0: kinetic stability.

    numerator = -Du*B.^2 + Dv*c*B - 2*sqrt(Du*Dv*c*B.^3);
    denominator = Du*B + Dv*c + 2*sqrt(Du*Dv*B*c);
    a_turing = numerator ./ denominator;
    tau = a_turing - A;  % tau > 0: continuous Turing regime.

    stable_mask = theta > 0;
    continuous_mask = stable_mask & (tau > 0);
end

% ========================================================================
% --- IE-S PARAMETER-ONLY TURING TEST (Proposition 5, Eq. 7.1) ------------
% D^S(ht) for IE-S: a point is discrete Turing-unstable iff, for sigma=-1
% (J1) or sigma=+1 (J2), the convex quadratic P^S_sigma has B^S_sigma<0 and
% positive discriminant, i.e. it goes negative for some mu>0. Implicit-Euler
% diffusion makes the denominator positive for all mu, so only the numerator
% sign matters and no modal spectrum is required.
function alg = IE_algebraic_turing_mask_gm(method, ht, A, B, c, gamma, Du, Dv)
    % IE--S implicit-in-diffusion algebraic Turing test.
    [fu, fv, gu, gv] = gierer_meinhardt_jacobian_scalar_arrays(A, B, c, gamma);

    parts = strsplit(method, '-');
    if ~strcmp(parts{1}, 'IE')
        error('This function is only for IE--S methods. Got: %s', method);
    end
    reaction_type = parts{2};

    [a11, a12, a21, a22, valid] = reaction_amplification_jacobian(reaction_type, ht, fu, fv, gu, gv);

    hom_stable = homogeneous_stability_from_reaction_matrix(a11, a12, a21, a22, valid);

    alpha = ht*Du;
    beta  = ht*Dv;
    Acoef = alpha*beta;

    [Bsig1, ~, Dsig1] = quadratic_coefficients_for_sigma(-1, a11, a12, a21, a22, alpha, beta, Acoef);
    [Bsig2, ~, Dsig2] = quadratic_coefficients_for_sigma(+1, a11, a12, a21, a22, alpha, beta, Acoef);

    J1_violated = hom_stable & (Bsig1 < 0) & (Dsig1 > 0);
    J2_violated = hom_stable & (Bsig2 < 0) & (Dsig2 > 0);

    alg = struct();
    alg.homogeneous_stable = hom_stable;
    alg.discrete_turing = J1_violated | J2_violated;
end

% ========================================================================
function [Bsig, Csig, Dsig] = quadratic_coefficients_for_sigma(sigma, a11, a12, a21, a22, alpha, beta, Acoef)
    Bsig = beta.*(1 + sigma.*a11) + alpha.*(1 + sigma.*a22);
    Csig = (1 + sigma.*a11).*(1 + sigma.*a22) - a12.*a21;
    Dsig = Bsig.^2 - 4*Acoef.*Csig;
end

% ========================================================================
function hom_stable = homogeneous_stability_from_reaction_matrix(a11, a12, a21, a22, valid)
    tau   = a11 + a22;
    delta = a11.*a22 - a12.*a21;

    discr = tau.^2 - 4*delta;
    rho_max = nan(size(tau));

    real_eigs    = discr >= 0;
    complex_eigs = discr < 0;

    rho_max(real_eigs) = max( ...
        abs((tau(real_eigs) + sqrt(discr(real_eigs)))./2), ...
        abs((tau(real_eigs) - sqrt(discr(real_eigs)))./2));

    rho_max(complex_eigs) = sqrt(delta(complex_eigs));

    hom_stable = valid & isfinite(rho_max) & (rho_max < 1);
end

% ========================================================================
function [fu, fv, gu, gv] = gierer_meinhardt_jacobian_scalar_arrays(A, B, c, gamma)
    fu = gamma * c * (B - A) ./ (A + B);
    fv = -gamma * c^2 * B.^2 ./ ((A + B).^2);
    gu = 2 * gamma * (A + B) ./ c;
    gv = -gamma * B;
end

% ========================================================================
function [a11, a12, a21, a22, valid] = reaction_amplification_jacobian(rtype, ht, fu, fv, gu, gv)
    valid = true(size(fu));

    % PE variants are linearly identical to the corresponding SE variants.
    switch rtype
        case 'PE'
            rtype = 'SE';
        case 'APE'
            rtype = 'ASE';
        case 'EVPE'
            rtype = 'EVSE';
        case 'EVAPE'
            rtype = 'EVASE';
    end

    switch rtype
        case 'EE'
            a11 = 1 + ht*fu;
            a12 = ht*fv;
            a21 = ht*gu;
            a22 = 1 + ht*gv;

        case 'SE'
            sf = 1 - ht*fu;
            valid = valid & (abs(sf) > 1e-13);
            sf(~valid) = NaN;
            a11 = 1./sf;
            a12 = ht*fv./sf;
            a21 = ht*gu./sf;
            a22 = 1 + ht*gv + ht^2*gu.*fv./sf;

        case 'EVSE'
            a11 = 1 + ht*fu;
            a12 = ht*fv;
            a21 = ht*gu.*(1 + ht*fu);
            a22 = 1 + ht*gv + ht^2*gu.*fv;

        case 'ASE'
            sg = 1 - ht*gv;
            valid = valid & (abs(sg) > 1e-13);
            sg(~valid) = NaN;
            a11 = 1 + ht*fu + ht^2*fv.*gu./sg;
            a12 = ht*fv./sg;
            a21 = ht*gu./sg;
            a22 = 1./sg;

        case 'EVASE'
            a11 = 1 + ht*fu + ht^2*fv.*gu;
            a12 = ht*fv.*(1 + ht*gv);
            a21 = ht*gu;
            a22 = 1 + ht*gv;

        otherwise
            error('Unknown reaction type: %s', rtype);
    end

    a11(~valid) = NaN; a12(~valid) = NaN;
    a21(~valid) = NaN; a22(~valid) = NaN;
end

% ========================================================================
% --- Figure 10 rendering ------------------------------------------------
% Semilog-x, REVERSED axis (large ht left). One curve G^S(ht) per IE-S
% family; markers every 4th ht for readability.
function fig = make_green_coverage_figure_IES(out)
    p = out.params;
    fig = figure('Name', [p.benchmark ' IE--S green coverage'], ...
        'Color', 'w', 'Position', [120 120 1050 600]);

    ax = axes(fig);
    hold(ax, 'on');

    h_full = p.ht_list(:).';
    for im = 1:numel(out.methods)
        label = out.method_labels{im};
        col = section_IE_method_color(label);
        g = out.G(im,:);

        semilogx(ax, h_full, g, '-', ...
            'LineWidth', 2.35, 'Color', col, 'DisplayName', label);

        marker_idx = 1:4:numel(h_full);
        semilogx(ax, h_full(marker_idx), g(marker_idx), 'o', ...
            'LineWidth', 1.0, 'MarkerSize', 4.0, 'Color', col, ...
            'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
    end

    style_green_axis_IE(ax);

    xlabel(ax, '$h_t$', 'Interpreter', 'latex');
    ylabel(ax, '$G^S(h_t)$', 'Interpreter', 'latex');
    title(ax, [benchmark_tex_label(p.benchmark) ': green coverage'], 'FontWeight', 'bold');

    lgd = legend(ax, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
        'Interpreter', 'tex', 'FontSize', 10);
    try
        lgd.NumColumns = 3;
    catch
    end
    title(lgd, 'IE--S methods');

    save_figure_multiple_formats(fig, [p.file_prefix '_green_coverage_only'], p.output_dir, p);
end

% ========================================================================
function style_green_axis_IE(ax)
    set(ax, 'FontSize', 10, 'Box', 'on', 'Layer', 'top', 'XDir', 'reverse');
    ax.Position = [0.10 0.23 0.86 0.66];
    grid(ax, 'on');
    ax.GridAlpha = 0.16;
    ax.MinorGridAlpha = 0.05;
    ax.XMinorGrid = 'on';
    ax.YMinorGrid = 'off';

    xlim(ax, [1e-2 0.5]);
    ylim(ax, [-0.035 1.065]);

    % Tick values must be increasing even with reversed x-axis.
    xticks(ax, [0.01 0.02 0.05 0.1 0.2 0.5]);
    xticklabels(ax, {'0.01','0.02','0.05','0.1','0.2','0.5'});
    ax.XTickLabelRotation = 35;
    ax.TickLabelInterpreter = 'latex';
    yticks(ax, 0:0.2:1);
end

% ========================================================================
function c = section_IE_method_color(method_label)
    if contains(method_label, 'EE')
        c = [0.00 0.35 0.80];
    elseif contains(method_label, 'EVSE')
        c = [0.50 0.00 0.70];
    elseif contains(method_label, 'SE') && ~contains(method_label, 'ASE')
        c = [0.00 0.55 0.20];
    elseif contains(method_label, 'EVASE')
        c = [0.65 0.00 0.25];
    elseif contains(method_label, 'ASE') && ~contains(method_label, 'EVASE')
        c = [0.95 0.45 0.00];
    else
        c = [0 0 0];
    end
end

% ========================================================================
function label = method_display_label(method)
    switch char(method)
        case 'IE-EE'
            label = 'IE--EE (IMEX)';
        case 'IE-SE'
            label = 'IE--SE/PE';
        case 'IE-EVSE'
            label = 'IE--EVSE/EVPE';
        case 'IE-ASE'
            label = 'IE--ASE/APE';
        case 'IE-EVASE'
            label = 'IE--EVASE/EVAPE';
        otherwise
            label = strrep(char(method), '-', '--');
    end
end

% ========================================================================
function label = benchmark_tex_label(bench)
    switch char(bench)
        case 'imex_spurious'
            label = 'Example 1';
        case 'iease_spurious'
            label = 'Example 2';
        otherwise
            label = strrep(char(bench), '_', '\_');
    end
end

% ========================================================================
function s = merge_structs(s, user)
    if isempty(user)
        return;
    end
    f = fieldnames(user);
    for k = 1:numel(f)
        s.(f{k}) = user.(f{k});
    end
end

% ========================================================================
function save_figure_multiple_formats(fig, basename, output_dir, p)
    ensure_output_dir(output_dir);
    drawnow;
    set(fig, 'PaperPositionMode', 'auto');

    if p.export_fig
        fig_file = fullfile(output_dir, [basename '.fig']);
        try
            savefig(fig, fig_file);
            fprintf('  Saved: %s\n', fig_file);
        catch ME
            warning('FIG skipped: %s', ME.message);
        end
    end

    if p.export_png
        png_file = fullfile(output_dir, [basename '.png']);
        try
            exportgraphics(fig, png_file, 'Resolution', 300, 'BackgroundColor', 'white');
            fprintf('  Saved: %s\n', png_file);
        catch ME
            warning('png export failed: %s. Trying print fallback.', ME.message);
            try
                print(fig, png_file, '-djpeg', '-r300');
                fprintf('  Saved: %s\n', png_file);
            catch ME2
                warning('png skipped: %s', ME2.message);
            end
        end
    end
end

% ========================================================================
function d = local_code_dir()
    f = mfilename('fullpath');
    d = fileparts(f);
    if isempty(d)
        d = pwd;
    end
end

% ========================================================================
function outdir = normalize_output_dir(outdir)
    if isempty(outdir)
        outdir = fullfile(local_code_dir(), 'figures_green_IES_clean');
        return;
    end

    if isstring(outdir)
        outdir = char(outdir);
    end

    is_windows_abs = numel(outdir) >= 3 && isletter(outdir(1)) && outdir(2) == ':' && ...
        (outdir(3) == '\' || outdir(3) == '/');
    is_unc = numel(outdir) >= 2 && outdir(1) == '\' && outdir(2) == '\';
    is_unix_abs = startsWith(outdir, filesep);

    if ~(is_windows_abs || is_unc || is_unix_abs)
        outdir = fullfile(local_code_dir(), outdir);
    end
end

% ========================================================================
function ensure_output_dir(outdir)
    if ~exist(outdir, 'dir')
        mkdir(outdir);
        fprintf('Created directory: %s\n', outdir);
    end
end
