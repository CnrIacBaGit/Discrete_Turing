function out = gierer_meinhardt_EX_S_Fi_figures_examples_v8_M500(user_params)
% =========================================================================
%  PAPER REPRODUCIBILITY SCRIPT  --  FIGURES 6 and 7
%
%  Monti, Diele, Marangi,
%  "Matrix-oriented splitting methods for discrete Turing instability in
%   the Gierer-Meinhardt model" (preprint, 2026).
%  Code: https://github.com/CnrIacBaGit/discrete_Turing
%
%  WHAT THIS FILE PRODUCES
%  -----------------------
%  The EX-S MODAL DIAGNOSTIC curves of Section 7.3 (exact-diffusion family):
%
%    * Figure 6 : Example 1 (Turing-STABLE benchmark). Left panel = all-mode
%                 margin m1_all = min_{mu>0} F1(mu); right panel = m2 =
%                 min_{mu>0} F2(mu), both as functions of ht. A margin going
%                 negative signals a fully discrete non-homogeneous
%                 instability on the retained modes.
%
%    * Figure 7 : Example 2 (continuous Turing benchmark). Left panel
%                 = margin m1_T restricted to the RETAINED continuous Turing
%                 modes {mu : h(mu)<0}; right panel = all-mode m2. m1_T<0 means
%                 the scheme DETECTS the continuous Turing band; staying >0
%                 means it SUPPRESSES it (adjoint families).
%
%  MESH / TRUNCATION
%    h ~ 0.1 finite-difference Neumann mesh, first M = 500 positive 2D modes
%    (matches the nonlinear benchmarks and Sec. 7.3.1).
%
%  HOMOGENEOUS-MODE THRESHOLDS
%    Coloured dashed vertical lines mark h_hom for each scheme (Table 5),
%    obtained here numerically as the smallest ht with rho(G_ht(0)) >= 1.
%
%  BENCHMARK PARAMETERS (Eqs. 4.12-4.13) and target steps
%    Example 1: Du=1, Dv=12,  gamma=10, c=0.4, (a,b)=(2,0.15),    ht^(1)=0.67
%    Example 2: Du=1, Dv=160, gamma=5,  c=1.0, (a,b)=(0.6933,2),  ht^(2)=0.05
% -------------------------------------------------------------------------
% Output directory, by default:
%   ./gm_figures_EXS_Fi
%
% Output files:
%   gm_example1_EXS_F1F2_scan.png/.fig
%   gm_example2_EXS_F1F2_scan.png/.fig
%   gm_EXS_Fi_summary.csv
% -------------------------------------------------------------------------

    if nargin < 1
        user_params = struct();
    end

    p = default_parameters();
    p = merge_structs(p,user_params);

    if ~exist(p.figures_dir,'dir')
        mkdir(p.figures_dir);
    end

    methods = { ...
        'EX-EE', ...
        'EX-SE', ...
        'EX-EVSE', ...
        'EX-ASE', ...
        'EX-EVASE'};

    out = struct();
    allRows = {};

    for ib = 1:numel(p.benchmarks)
        benchName = p.benchmarks{ib};
        cfg = benchmark_config(benchName,p);

        fprintf('\n============================================================\n');
        fprintf('EX--S F_i benchmark: %s\n',cfg.name);
        fprintf('============================================================\n');
        fprintf('Du=%.10g, Dv=%.10g, gamma=%.10g, c=%.10g, a=%.10g, b=%.10g\n', ...
            cfg.Du,cfg.Dv,cfg.gamma,cfg.c,cfg.a,cfg.b);

        hx = cfg.lx/(cfg.Nx+1);
        hy = cfg.ly/(cfg.Ny+1);
        hplot = min(hx,hy);

        mu = admissible_modes_neumann_fd(cfg.Nx,cfg.Ny,cfg.lx,cfg.ly,cfg.max_modes);
        Hmu = turing_poly_gm(mu,cfg.Du,cfg.Dv,cfg.gamma,cfg.a,cfg.b,cfg.c);
        maskT = (Hmu < 0);

        [fu,fv,gu,gv] = gm_jacobian(cfg.a,cfg.b,cfg.c,cfg.gamma);
        cont = continuous_diagnostics(cfg.Du,cfg.Dv,cfg.gamma,cfg.a,cfg.b,cfg.c);

        fprintf('h ≈ %.6g, positive retained modes = %d\n',hplot,numel(mu));
        fprintf('continuous: trace=%.6g, det=%.6g, s=%.6g, min h(mu)=%.6g\n', ...
            cont.trJ,cont.detJ,cont.sT,cont.hmin_continuous);
        fprintf('retained modes in continuous Turing band = %d\n',nnz(maskT));

        nht = numel(cfg.ht_list);
        results = struct();

        for im = 1:numel(methods)
            method = methods{im};
            fname = matlab.lang.makeValidName(method);

            minF1_all = nan(1,nht);
            minF1_TuringBand = nan(1,nht);
            minF2_all = nan(1,nht);
            rho0 = nan(1,nht);
            maxrho = nan(1,nht);
            mu_at_maxrho = nan(1,nht);

            for jt = 1:nht
                ht = cfg.ht_list(jt);

                [F1vals,F2vals,rhovals,valid] = EX_F1_F2_rho_over_modes( ...
                    method,ht,mu,fu,fv,gu,gv,cfg.Du,cfg.Dv);

                if valid
                    minF1_all(jt) = min(F1vals);
                    minF2_all(jt) = min(F2vals);
                    [maxrho(jt),idxMax] = max(rhovals);
                    mu_at_maxrho(jt) = mu(idxMax);

                    if any(maskT)
                        minF1_TuringBand(jt) = min(F1vals(maskT));
                    end
                end

                % Homogeneous mode.
                [~,~,rhoHom,valid0] = EX_F1_F2_rho_over_modes( ...
                    method,ht,0,fu,fv,gu,gv,cfg.Du,cfg.Dv);
                if valid0
                    rho0(jt) = rhoHom;
                end
            end

            results.(fname) = struct( ...
                'method',method, ...
                'minF1_all',minF1_all, ...
                'minF1_TuringBand',minF1_TuringBand, ...
                'minF2_all',minF2_all, ...
                'rho0',rho0, ...
                'maxrho',maxrho, ...
                'mu_at_maxrho',mu_at_maxrho);

            [~,jtTarget] = min(abs(cfg.ht_list - cfg.ht_target));
            if cfg.has_continuous_Turing
                F1diag = minF1_TuringBand(jtTarget);
            else
                F1diag = minF1_all(jtTarget);
            end

            allRows(end+1,:) = {cfg.name, method_label(method), cfg.ht_list(jtTarget), ...
                cfg.has_continuous_Turing, nnz(maskT), ...
                F1diag, minF2_all(jtTarget), rho0(jtTarget), ...
                maxrho(jtTarget), mu_at_maxrho(jtTarget)}; %#ok<AGROW>
        end

        fieldName = matlab.lang.makeValidName(cfg.name);
        out.(fieldName) = struct();
        out.(fieldName).config = cfg;
        out.(fieldName).methods = methods;
        out.(fieldName).mu = mu;
        out.(fieldName).Hmu = Hmu;
        out.(fieldName).maskT = maskT;
        out.(fieldName).results = results;
        out.(fieldName).hplot = hplot;
        out.(fieldName).continuous = cont;

        if p.make_figures
            make_EX_F1F2_figure(cfg,methods,results,maskT,p.figures_dir);
        end
    end

    if ~isempty(allRows)
        summaryTable = cell2table(allRows, 'VariableNames', { ...
            'benchmark','method','ht_target','has_continuous_Turing', ...
            'n_discrete_Turing_modes','F1_diagnostic','minF2_all', ...
            'rho0','maxrho','mu_at_maxrho'});
        writetable(summaryTable, fullfile(p.figures_dir,'gm_EXS_Fi_summary.csv'));
        out.summaryTable = summaryTable;
    end
end

% ========================================================================
function p = default_parameters()
    p = struct();

    p.benchmarks = {'example1_imex','example2_iease'};
    p.target_h = 0.1;
    p.make_figures = true;
    p.figures_dir = fullfile(pwd,'Figures_gm');

    % Plotting options.
    p.show_homogeneous_thresholds = true;
    p.show_ht_target_axis_marker = true;

    % Retain the same ordering used in the IE--S parameter-plane figures:
    % EE, SE/PE, EVSE/EVPE, ASE/APE, EVASE/EVAPE.
    p.plot_methods_example1 = {'EX-EE','EX-SE','EX-EVSE','EX-ASE','EX-EVASE'};
    p.plot_methods_example2 = {'EX-EE','EX-SE','EX-EVSE','EX-ASE','EX-EVASE'};
end

% ========================================================================
function cfg = benchmark_config(name,p)

    switch lower(string(name))

        case "example1_imex"
            cfg.name = 'example1_imex';
            cfg.description = ['EX--S diagnostic near the IMEX stable ' ...
                'spurious-pattern benchmark.'];
            cfg.Du = 1.0;
            cfg.Dv = 12.0;
            cfg.gamma = 10.0;
            cfg.c = 0.4;
            cfg.a = 2.0;
            cfg.b = 0.15;
            cfg.lx = 20.0;
            cfg.ly = 20.0;
            cfg.ht_target = 0.67;
            cfg.ht_list = unique(sort([ ...
                logspace(log10(1e-4),log10(1.5),1000), cfg.ht_target]));
            cfg.max_modes = 500;  % retain the first M=500 positive Neumann modes
            cfg.has_continuous_Turing = false;
            cfg.F1_label = '$\min_{\mu>0}F_1$';
            cfg.F1_title = 'F_1 diagnostic';
            cfg.F2_label = '$\min_{\mu>0}F_2$';
            cfg.F2_title = 'F_2 diagnostic';
            cfg.figure_title = 'Example 1: EX--S diagnostic in a Turing-stable benchmark';
            cfg.ht_marker_label = 'h_t^{(1)}';
            cfg.plot_methods = p.plot_methods_example1;
            cfg.file_prefix = 'gm_example1_EXS';
            cfg.show_homogeneous_thresholds = true;

        case "example2_iease"
            cfg.name = 'example2_iease';
            cfg.description = ['EX--S diagnostic near the purely continuous ' ...
                'Turing benchmark.'];
            cfg.Du = 1.0;
            cfg.Dv = 160.0;
            cfg.gamma = 5.0;
            cfg.c = 1.0;
            cfg.a = 0.6933;
            cfg.b = 2.0;
            cfg.lx = 15.0;
            cfg.ly = 15.0;
            cfg.ht_target = 0.05;
            cfg.ht_list = unique(sort([ ...
                logspace(log10(1e-5),log10(0.12),900), cfg.ht_target]));
            cfg.max_modes = 500;  % retain the first M=500 positive Neumann modes
            cfg.has_continuous_Turing = true;
            cfg.F1_label = '$\min_{\mu\in\mathcal{T}_h}F_1$';
            cfg.F1_title = 'F_1 diagnostic on the retained Turing modes';
            cfg.F2_label = '$\min_{\mu>0}F_2$';
            cfg.F2_title = 'F_2 diagnostic';
            cfg.figure_title = 'Example 2: EX--S diagnostic in a genuine Turing benchmark';
            cfg.ht_marker_label = 'h_t^{(2)}';
            cfg.plot_methods = p.plot_methods_example2;
            cfg.file_prefix = 'gm_example2_EXS';
            cfg.show_homogeneous_thresholds = false;

        otherwise
            error('Unknown benchmark "%s".',name);
    end

    if ~isfield(cfg,'show_homogeneous_thresholds')
        cfg.show_homogeneous_thresholds = p.show_homogeneous_thresholds;
    end
    cfg.show_ht_target_axis_marker = p.show_ht_target_axis_marker;

    cfg.Nx = round(cfg.lx/p.target_h)-1;
    cfg.Ny = round(cfg.ly/p.target_h)-1;
end

% ========================================================================
function make_EX_F1F2_figure(cfg,methods,results,maskT,figures_dir)

    plot_methods = cfg.plot_methods;

    fig = figure('Name',[cfg.name ' EX--S F1-F2 scan'], ...
        'Color','w','Position',[100 100 1280 520]);

    tl = tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

    % ------------------------------------------------------------
    % Left: F1 diagnostic.
    % ------------------------------------------------------------
    ax1 = nexttile(tl);
    hold(ax1,'on');

    method_handles = gobjects(0);
    method_labels = {};

    for k = 1:numel(plot_methods)
        method = plot_methods{k};
        fname = matlab.lang.makeValidName(method);

        if cfg.has_continuous_Turing && any(maskT)
            y = results.(fname).minF1_TuringBand;
        else
            y = results.(fname).minF1_all;
        end

        h = semilogx(ax1,cfg.ht_list,y,'LineWidth',1.9, ...
            'Color',method_color(method), ...
            'LineStyle','-', ...
            'DisplayName',method_label(method));
        method_handles(end+1) = h; %#ok<AGROW>
        method_labels{end+1} = method_label(method); %#ok<AGROW>
    end

    yline(ax1,0,'k--','LineWidth',1.0,'HandleVisibility','off');
    xlabel(ax1,'h_t');
    ylabel(ax1,cfg.F1_label,'Interpreter','latex');
    title(ax1,cfg.F1_title,'Interpreter','none');
    grid(ax1,'on');
    box(ax1,'on');

    % Homogeneous-mode thresholds: one vertical dotted line per method.
    if isfield(cfg,'show_homogeneous_thresholds')
        showHom = cfg.show_homogeneous_thresholds;
    else
        showHom = true;
    end
    if showHom
        plot_homogeneous_thresholds(ax1,cfg,plot_methods,results);
    end

    % Mark h_t^(1) or h_t^(2) only on the x-axis, not with a full vertical line.
    if isfield(cfg,'show_ht_target_axis_marker')
        showTarget = cfg.show_ht_target_axis_marker;
    else
        showTarget = true;
    end
    if showTarget
        add_ht_axis_marker(ax1,cfg.ht_target,cfg.ht_marker_label);
    end

    % ------------------------------------------------------------
    % Right: F2 over all positive retained modes.
    % ------------------------------------------------------------
    ax2 = nexttile(tl);
    hold(ax2,'on');

    for k = 1:numel(plot_methods)
        method = plot_methods{k};
        fname = matlab.lang.makeValidName(method);

        y = results.(fname).minF2_all;

        semilogx(ax2,cfg.ht_list,y,'LineWidth',1.9, ...
            'Color',method_color(method), ...
            'LineStyle','-', ...
            'DisplayName',method_label(method));
    end

    yline(ax2,0,'k--','LineWidth',1.0,'HandleVisibility','off');
    xlabel(ax2,'h_t');
    ylabel(ax2,cfg.F2_label,'Interpreter','latex');
    title(ax2,cfg.F2_title,'Interpreter','none');
    grid(ax2,'on');
    box(ax2,'on');

    if showHom
        plot_homogeneous_thresholds(ax2,cfg,plot_methods,results);
    end

    if showTarget
        add_ht_axis_marker(ax2,cfg.ht_target,cfg.ht_marker_label);
    end

    % Legend: keep method curves; add the homogeneous-threshold proxy only
    % when the thresholds are actually plotted for the current benchmark.
    hold(ax2,'on');
    proxyTarget = plot(ax2,nan,nan,'kv','MarkerFaceColor','k','MarkerSize',5);

    if showHom
        proxyHom = plot(ax2,nan,nan,'k--','LineWidth',2.0);
        legendHandles = [method_handles(:); proxyHom; proxyTarget];
        legendLabels = [method_labels(:); {'homogeneous-mode threshold'}; {cfg.ht_marker_label}];
    else
        legendHandles = [method_handles(:); proxyTarget];
        legendLabels = [method_labels(:); {cfg.ht_marker_label}];
    end

    lgd = legend(ax2,legendHandles,legendLabels, ...
        'Interpreter','tex','FontSize',10);
    lgd.Layout.Tile = 'south';
    lgd.Orientation = 'horizontal';  % all entries on a single row
    lgd.NumColumns = numel(legendHandles);
    title(lgd,'EX--S methods');
    sgtitle(tl,cfg.figure_title,'FontWeight','bold');

    save_figure(fig,fullfile(figures_dir,[cfg.file_prefix '_F1F2_scan']));
end

% ========================================================================
function plot_homogeneous_thresholds(ax,cfg,plot_methods,results)
    yl = ylim(ax);
    for k = 1:numel(plot_methods)
        method = plot_methods{k};
        fname = matlab.lang.makeValidName(method);

        hhom = homogeneous_threshold_from_rho(cfg.ht_list,results.(fname).rho0);

        if isfinite(hhom) && hhom > min(cfg.ht_list) && hhom < max(cfg.ht_list)
            plot(ax,[hhom hhom],yl,'--', ...
                'Color',method_color(method), ...
                'LineWidth',2.0, ...
                'HandleVisibility','off');
        end
    end
    ylim(ax,yl);
end

% ========================================================================
% --- Numerical homogeneous-mode threshold h_hom (Table 5) ---------------
% Smallest ht at which rho(G_ht(0)) reaches 1; drawn as a dashed vertical
% line per scheme.
function hhom = homogeneous_threshold_from_rho(ht_list,rho0)
    % Estimate the first crossing rho0 = 1.
    % We use the first transition from rho0<1 to rho0>=1 and interpolate
    % linearly in h_t. If no crossing is detected, NaN is returned.

    hhom = NaN;

    valid = isfinite(ht_list) & isfinite(rho0);
    h = ht_list(valid);
    r = rho0(valid);

    if numel(h) < 2
        return;
    end

    [h,ord] = sort(h);
    r = r(ord);

    q = r - 1;
    idx = find(q(1:end-1) < 0 & q(2:end) >= 0, 1, 'first');

    if isempty(idx)
        return;
    end

    h1 = h(idx);    h2 = h(idx+1);
    q1 = q(idx);    q2 = q(idx+1);

    if abs(q2-q1) < eps
        hhom = h2;
    else
        hhom = h1 + (0-q1)*(h2-h1)/(q2-q1);
    end
end

% ========================================================================
function add_ht_axis_marker(ax,ht_value,labelText)
    % Place h_t^(1) or h_t^(2) on the x-axis only, avoiding a full vertical line.

    yl = ylim(ax);
    y0 = yl(1);
    yr = yl(2)-yl(1);

    hold(ax,'on');
    plot(ax,ht_value,y0,'kv', ...
        'MarkerFaceColor','k', ...
        'MarkerSize',5, ...
        'HandleVisibility','off');

    text(ax,ht_value,y0 + 0.035*yr,labelText, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', ...
        'FontSize',8, ...
        'Interpreter','tex', ...
        'Color','k', ...
        'Clipping','on');
end

% ========================================================================
% --- EX-S MODAL JURY FUNCTIONS F1,F2 and spectral radius (Eq. 6.4/7.4) ---
% x = exp(-ht*Du*mu), r = Dv/Du. F1 (sigma=-1) carries the continuous Turing
% mechanism; F2 (sigma=+1) is the purely discrete constraint. rho is the
% spectral radius of the modal 2x2 amplification matrix (used for the
% homogeneous threshold and the max-mode diagnostics).
function [F1,F2,rho,valid] = EX_F1_F2_rho_over_modes(method,ht,mu,fu,fv,gu,gv,Du,Dv)

    [a11,a12,a21,a22,valid] = reaction_amplification_jacobian(method,ht,fu,fv,gu,gv);

    if ~valid
        F1 = NaN(size(mu));
        F2 = NaN(size(mu));
        rho = NaN(size(mu));
        return
    end

    parts = strsplit(method,'-');
    dtype = parts{1};
    if ~strcmp(dtype,'EX')
        error('This diagnostic is only for EX--S methods.');
    end

    x = exp(-ht*Du*mu);
    r = Dv/Du;
    detA = a11*a22 - a12*a21;

    F1 = EX_F_sigma(-1,x,r,a11,a22,detA);
    F2 = EX_F_sigma(+1,x,r,a11,a22,detA);

    tau = a11*x + a22*x.^r;
    detG = detA*x.^(1+r);
    rho = spectral_radius_from_trace_det(tau,detG);
end

% --- Generalized-polynomial Jury function (Eq. 7.4) ---------------------
% F^S_i(x) = 1 + sigma*a11*x + sigma*a22*x^r + det(A^S)*x^(1+r), x in (0,1).
function F = EX_F_sigma(sigma,x,r,a11,a22,detA)
    F = 1 + sigma*a11*x + sigma*a22*x.^r + detA*x.^(1+r);
end

% ========================================================================
function [a11,a12,a21,a22,valid] = reaction_amplification_jacobian(method,ht,fu,fv,gu,gv)

    parts = strsplit(method,'-');
    rtype = parts{2};

    % Linear Jacobian equivalence for Poisson variants.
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

    valid = true;

    switch rtype
        case 'EE'
            a11 = 1 + ht*fu;
            a12 = ht*fv;
            a21 = ht*gu;
            a22 = 1 + ht*gv;

        case 'ASE'
            sg = 1 - ht*gv;
            valid = abs(sg)>1e-13;
            a11 = 1 + ht*fu + ht^2*fv*gu/sg;
            a12 = ht*fv/sg;
            a21 = ht*gu/sg;
            a22 = 1/sg;

        case 'SE'
            sf = 1 - ht*fu;
            valid = abs(sf)>1e-13;
            a11 = 1/sf;
            a12 = ht*fv/sf;
            a21 = ht*gu/sf;
            a22 = 1 + ht*gv + ht^2*gu*fv/sf;

        case 'EVSE'
            a11 = 1 + ht*fu;
            a12 = ht*fv;
            a21 = ht*gu*(1 + ht*fu);
            a22 = 1 + ht*gv + ht^2*gu*fv;

        case 'EVASE'
            a11 = 1 + ht*fu + ht^2*fv*gu;
            a12 = ht*fv*(1 + ht*gv);
            a21 = ht*gu;
            a22 = 1 + ht*gv;

        otherwise
            error('Unknown reaction type %s',rtype);
    end
end

% ========================================================================
% --- rho(G) from trace/determinant --------------------------------------
% Real eigenvalues when tau^2 >= 4*detG (take max |lambda|); complex pair
% otherwise (rho = sqrt(detG)).
function rho = spectral_radius_from_trace_det(tau,detG)
    disc = tau.^2 - 4*detG;
    sqrtDisc = sqrt(max(disc,0));

    lambda1 = (tau + sqrtDisc)/2;
    lambda2 = (tau - sqrtDisc)/2;

    rho = zeros(size(tau));
    realMask = disc >= 0;

    rho(realMask) = max(abs(lambda1(realMask)),abs(lambda2(realMask)));
    rho(~realMask) = sqrt(max(detG(~realMask),0));
end

% ========================================================================
% --- Retained positive 2D Neumann modes (h ~ 0.1, first M=500) -----------
function mu = admissible_modes_neumann_fd(Nx,Ny,Lx,Ly,max_modes)
    % Finite-difference Neumann eigenvalues for -Delta, sorted.
    hx = Lx/(Nx+1);
    hy = Ly/(Ny+1);

    ix = 0:Nx;
    iy = 0:Ny;

    mux = 4/hx^2 * sin(ix*pi/(2*(Nx+1))).^2;
    muy = 4/hy^2 * sin(iy*pi/(2*(Ny+1))).^2;

    vals = [];
    for i = 1:numel(mux)
        for j = 1:numel(muy)
            z = mux(i) + muy(j);
            if z > 1e-14
                vals(end+1) = z; %#ok<AGROW>
            end
        end
    end

    vals = sort(vals);
    mu = vals(1:min(max_modes,numel(vals)));
end

% ========================================================================
% --- Continuous Turing polynomial h(mu) (Eq. 4.6) -----------------------
% h(mu)=Du*Dv*mu^2 - (Du*gv+Dv*fu)*mu + det(J*); h(mu)<0 defines the
% continuous Turing band, used to restrict the m1_T margin in Example 2.
function Hmu = turing_poly_gm(mu,Du,Dv,gamma,a,b,c)
    [fu,fv,gu,gv] = gm_jacobian(a,b,c,gamma);
    Delta = fu*gv - fv*gu;
    s = Du*gv + Dv*fu;
    Hmu = Du*Dv*mu.^2 - s*mu + Delta;
end

function cont = continuous_diagnostics(Du,Dv,gamma,a,b,c)
    [fu,fv,gu,gv] = gm_jacobian(a,b,c,gamma);
    Delta = fu*gv - fv*gu;
    s = Du*gv + Dv*fu;

    cont.trJ = fu + gv;
    cont.detJ = Delta;
    cont.sT = s;

    if s > 0
        muStar = s/(2*Du*Dv);
        cont.muStar = muStar;
        cont.hmin_continuous = Du*Dv*muStar^2 - s*muStar + Delta;
    else
        cont.muStar = NaN;
        cont.hmin_continuous = Delta;
    end
end

function [fu,fv,gu,gv] = gm_jacobian(a,b,c,gamma)
    fu = gamma*c*(b-a)/(a+b);
    fv = -gamma*c^2*b^2/(a+b)^2;
    gu = 2*gamma*(a+b)/c;
    gv = -gamma*b;
end

% ========================================================================
function c = method_color(method)
    % High-contrast palette for the five EX--S representatives.
    % IMPORTANT: check EVSE and EVASE before SE/ASE, otherwise EVSE is
    % caught by the generic "SE" condition and the two curves become green.
    if contains(method,'EE')
        % EX--EE
        c = [0.00 0.35 0.80];      % blue
    elseif contains(method,'EVSE')
        % EX--EVSE/EVPE
        c = [0.50 0.00 0.70];      % purple
    elseif contains(method,'SE') && ~contains(method,'ASE')
        % EX--SE/PE
        c = [0.00 0.55 0.20];      % green
    elseif contains(method,'EVASE')
        % EX--EVASE/EVAPE
        c = [0.65 0.00 0.25];      % burgundy
    elseif contains(method,'ASE') && ~contains(method,'EVASE')
        % EX--ASE/APE
        c = [0.95 0.45 0.00];      % orange
    else
        c = [0 0 0];
    end
end

function label = method_label(method)
    switch method
        case 'EX-EE'
            label = 'EX--EE';
        case {'EX-SE','EX-PE'}
            label = 'EX--SE/PE';
        case {'EX-EVSE','EX-EVPE'}
            label = 'EX--EVSE/EVPE';
        case {'EX-ASE','EX-APE'}
            label = 'EX--ASE/APE';
        case {'EX-EVASE','EX-EVAPE'}
            label = 'EX--EVASE/EVAPE';
        otherwise
            label = strrep(method,'-','--');
    end
end

% ========================================================================
function save_figure(fig,basefilename)
    drawnow;
    set(fig,'PaperPositionMode','auto');
    try
        exportgraphics(fig,[basefilename '.png'], ...
            'Resolution',300,'BackgroundColor','white');
    catch
        print(fig,[basefilename '.png'],'-dpng','-r300');
    end

    try
        savefig(fig,[basefilename '.fig']);
    catch
    end

    fprintf('Saved figure set: %s.[png/fig]\n',basefilename);
end

% ========================================================================
function s = merge_structs(s,user)
    if isempty(user)
        return;
    end
    f = fieldnames(user);
    for k = 1:numel(f)
        s.(f{k}) = user.(f{k});
    end
end
