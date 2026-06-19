function out = gm_EXS_green_coverage_figures(user_params)
% =========================================================================
%  PAPER REPRODUCIBILITY SCRIPT  --  FIGURE 11
%
%  Monti, Diele, Marangi,
%  "Matrix-oriented splitting methods for discrete Turing instability in
%   the Gierer-Meinhardt model" (preprint, 2026).
%  Code: https://github.com/CnrIacBaGit/discrete_Turing
%
%  WHAT THIS FILE PRODUCES
%  -----------------------
%  The EX-S GREEN-COVERAGE curves of Section 7.4 (Figure 11):
%    panel (a) Example 1 (Turing-stable benchmark),
%    panel (b) Example 2 (genuine continuous Turing benchmark),
%  each curve G^S(ht) for the five EX-S families, ht in [1e-2, 0.5],
%  x-axis REVERSED (large ht left, small ht right).
%
%  BENCHMARK PARAMETERS (Eqs. 4.12-4.13)
%    Example 1 ('imex_spurious') : Du=1, Dv=12,  gamma=10, c=0.4
%    Example 2 ('iease_spurious'): Du=1, Dv=160, gamma=5,  c=1.0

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
    fprintf('EX--S green-coverage figures only: %d benchmark(s)\n', numel(benchmarks));
    fprintf('============================================================\n');

    for k = 1:numel(benchmarks)
        params_k = user_params;
        params_k.benchmark = char(benchmarks{k});

        fprintf('\n--- Benchmark %d/%d: %s ---\n', k, numel(benchmarks), params_k.benchmark);
        out.(matlab.lang.makeValidName(params_k.benchmark)) = run_one_green_coverage_benchmark(params_k);
    end

    fprintf('\nCompleted EX--S green-coverage figure generation.\n');
end

% ========================================================================
function out = run_one_green_coverage_benchmark(user_params)

    p = default_parameters();
    p = merge_structs(p, user_params);
    p = refresh_benchmark_parameters(p);
    p.output_dir = normalize_output_dir(p.output_dir);
    ensure_output_dir(p.output_dir);

    [methods, method_labels] = EXS_methods_and_labels();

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
    mu = admissible_modes_ecdf_neumann(Nx, Ny, p.lx, p.ly, p.max_modes);

    n_methods = numel(methods);
    n_ht = numel(p.ht_list);
    G = nan(n_methods, n_ht);

    fprintf('Grid: Nx = %d, Ny = %d, h = %.6g, retained modes = %d\n', ...
        Nx, Ny, h, numel(mu));
    fprintf('Parameter window: a in [%.4g, %.4g], b in [%.4g, %.4g]\n', ...
        min(a_vals), max(a_vals), min(b_vals), max(b_vals));
    fprintf('Continuous Turing fraction = %.4f\n', cont_area/numel(continuous_mask));

    for im = 1:n_methods
        method = methods{im};
        fprintf('  Computing %s\n', method_display_label(method));

        for jt = 1:n_ht
            ht = p.ht_list(jt);

            hom_stable = homogeneous_discrete_stable_mask_gm(method, ht, Agrid, Bgrid, p.c, p.gamma);
            disc_turing = fully_discrete_turing_mask_gm(method, ht, mu, Agrid, Bgrid, p.c, p.gamma, p.Du, p.Dv);
            disc_turing = disc_turing & hom_stable;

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
    out.mu = mu;

    out.figure = make_green_coverage_figure_EXS(out);
end

% ========================================================================
function p = default_parameters()
    p = struct();

    p.benchmark = 'both';

    % Fixed spatial mesh h approximately 0.1, as in the EX--S section.
    p.target_h = 0.1;
    p.Nx = [];
    p.Ny = [];

    % Same h_t interval used for green coverage in the paper.
    p.ht_list = sort(logspace(log10(1e-2), log10(0.5), 28), 'descend');

    % Retained positive two-dimensional Neumann modes.
    p.max_modes = 500;

    % Exports.
    p.output_dir = fullfile(local_code_dir(), 'Figures_gm');
    p.file_prefix = 'gm_EXS_green_coverage';

    % Plot style.
    p.export_fig = true;
    p.export_png = true;
end

% ========================================================================
function p = refresh_benchmark_parameters(p)

    switch lower(char(string(p.benchmark)))
        case 'imex_spurious'
            % Example 1: continuous Turing-stable benchmark.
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
            p.file_prefix = 'gm_EX_only_imex_spurious';

        case 'iease_spurious'
            % Example 2: genuine continuous Turing benchmark.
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
            p.file_prefix = 'gm_EX_only_iease_spurious';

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
function [methods, labels] = EXS_methods_and_labels()
    methods = {'EX-EE','EX-SE','EX-EVSE','EX-ASE','EX-EVASE'};
    labels  = {'EX--EE','EX--SE/PE','EX--EVSE/EVPE','EX--ASE/APE','EX--EVASE/EVAPE'};
end

% ========================================================================
% --- CONTINUOUS Turing region C used in the denominator of G^S (Eq. 7.8) -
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
% --- Homogeneous-mode admissibility at mu=0 (rho(G_ht(0))<1) ------------
% Diffusion factors are 1 at mu=0, so this only involves the reaction
% amplification matrix A^S; equivalent to 0 < ht < h_hom.
function hom_stable = homogeneous_discrete_stable_mask_gm(method, ht, A, B, c, gamma)
    [fu, fv, gu, gv] = gierer_meinhardt_jacobian_scalar_arrays(A, B, c, gamma);

    parts = strsplit(method, '-');
    reaction_type = parts{2};

    [a11, a12, a21, a22, valid] = reaction_amplification_jacobian(reaction_type, ht, fu, fv, gu, gv);

    tau = a11 + a22;
    delta = a11.*a22 - a12.*a21;
    rho_sq = tau.^2 - 4*delta;

    has_complex = rho_sq < 0;
    rho_max = nan(size(tau));
    rho_max(has_complex) = sqrt(delta(has_complex));
    rho_max(~has_complex) = max(abs((tau(~has_complex) + sqrt(rho_sq(~has_complex)))/2), ...
                                 abs((tau(~has_complex) - sqrt(rho_sq(~has_complex)))/2));

    hom_stable = valid & isfinite(rho_max) & (rho_max < 1);
end

% ========================================================================
% --- EX-S fully discrete Turing region D^S(ht) (MESH-DEPENDENT) ----------
% For EX-S there is no parameter-only test: diffusion factors are
% bu=exp(-ht*Du*mu), bv=exp(-ht*Dv*mu). Scan the retained Neumann modes mu,
% build the modal 2x2 amplification matrix and flag the point if its
% spectral radius exceeds 1 on any mu>0 (Sec. 7.3, Eqs. 7.3-7.5).
function disc_turing = fully_discrete_turing_mask_gm(method, ht, mu, A, B, c, gamma, Du, Dv)
    [fu, fv, gu, gv] = gierer_meinhardt_jacobian_scalar_arrays(A, B, c, gamma);

    parts = strsplit(method, '-');
    diffusion_type = parts{1};
    reaction_type = parts{2};

    switch diffusion_type
        case 'EX'
            bu = @(z) exp(-ht*Du*z);
            bv = @(z) exp(-ht*Dv*z);
        otherwise
            error('This clean script is restricted to EX--S schemes. Unknown diffusion type: %s', diffusion_type);
    end

    [a11, a12, a21, a22, valid] = reaction_amplification_jacobian(reaction_type, ht, fu, fv, gu, gv);

    unstable = false(size(A));

    for k = 1:numel(mu)
        z = mu(k);
        bu_z = bu(z);
        bv_z = bv(z);

        g11 = bu_z .* a11;
        g12 = bu_z .* a12;
        g21 = bv_z .* a21;
        g22 = bv_z .* a22;

        tau_g = g11 + g22;
        delta_g = g11.*g22 - g12.*g21;
        rho_sq_g = tau_g.^2 - 4*delta_g;

        has_complex = rho_sq_g < 0;
        rho_max_g = nan(size(tau_g));
        rho_max_g(has_complex) = sqrt(delta_g(has_complex));
        rho_max_g(~has_complex) = max(abs((tau_g(~has_complex) + sqrt(rho_sq_g(~has_complex)))/2), ...
                                       abs((tau_g(~has_complex) - sqrt(rho_sq_g(~has_complex)))/2));

        unstable = unstable | (valid & isfinite(rho_max_g) & (rho_max_g > 1));
    end

    disc_turing = unstable;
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
% --- Figure 11 rendering ------------------------------------------------
% Semilog-x, REVERSED axis (large ht left). One curve G^S(ht) per EX-S
% family; markers every 4th ht for readability.
function fig = make_green_coverage_figure_EXS(out)
    p = out.params;
    fig = figure('Name', [p.benchmark ' EX--S green coverage'], ...
        'Color', 'w', 'Position', [120 120 1050 600]);

    ax = axes(fig);
    hold(ax, 'on');

    h_full = p.ht_list(:).';
    for im = 1:numel(out.methods)
        label = out.method_labels{im};
        col = section74_EX_method_color(label);
        g = out.G(im,:);

        semilogx(ax, h_full, g, '-', ...
            'LineWidth', 2.35, 'Color', col, 'DisplayName', label);

        marker_idx = 1:4:numel(h_full);
        semilogx(ax, h_full(marker_idx), g(marker_idx), 'o', ...
            'LineWidth', 1.0, 'MarkerSize', 4.0, 'Color', col, ...
            'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
    end

    style_green_axis_EX(ax);

    xlabel(ax, '$h_t$', 'Interpreter', 'latex');
    ylabel(ax, '$G^S(h_t)$', 'Interpreter', 'latex');
    title(ax, [benchmark_tex_label(p.benchmark) ': green coverage'], 'FontWeight', 'bold');

    lgd = legend(ax, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
        'Interpreter', 'tex', 'FontSize', 10);
    try
        lgd.NumColumns = 3;
    catch
    end
    title(lgd, 'EX--S methods');

    save_figure_multiple_formats(fig, [p.file_prefix '_green_coverage_only'], p.output_dir, p);
end

% ========================================================================
function style_green_axis_EX(ax)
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
function c = section74_EX_method_color(method_label)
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
        case 'EX-EE'
            label = 'EX--EE';
        case 'EX-SE'
            label = 'EX--SE/PE';
        case 'EX-EVSE'
            label = 'EX--EVSE/EVPE';
        case 'EX-ASE'
            label = 'EX--ASE/APE';
        case 'EX-EVASE'
            label = 'EX--EVASE/EVAPE';
        otherwise
            label = strrep(char(method), '-', '--');
    end
end

% ========================================================================
function label = benchmark_tex_label(bench)
    switch char(bench)
        case 'imex_spurious'
            label = 'Example 1: Turing-stable benchmark';
        case 'iease_spurious'
            label = 'Example 2: genuine continuous Turing benchmark';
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
        outdir = fullfile(local_code_dir(), 'figures_green_EXS_clean');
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

% ========================================================================
function mu = admissible_modes_ecdf_neumann(Nx, Ny, Lx, Ly, max_modes)
    % Positive two-dimensional Neumann eigenvalues for the ECDF grid.
    % This is the same retained modal set used in the original script.
    hx = Lx/(Nx + 1);
    hy = Ly/(Ny + 1);

    ix = 0:Nx;
    iy = 0:Ny;

    mux = 4/hx^2 * sin(ix*pi/(2*(Nx + 1))).^2;
    muy = 4/hy^2 * sin(iy*pi/(2*(Ny + 1))).^2;

    vals = zeros((Nx+1)*(Ny+1), 1);
    n = 0;
    for i = 1:numel(mux)
        for j = 1:numel(muy)
            z = mux(i) + muy(j);
            if z > 1e-14
                n = n + 1;
                vals(n) = z;
            end
        end
    end

    vals = sort(vals(1:n));

    if nargin < 5 || isempty(max_modes) || max_modes <= 0
        mu = vals;
    else
        mu = vals(1:min(max_modes, numel(vals)));
    end
end
