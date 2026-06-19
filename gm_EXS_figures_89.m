function out = gm_EXS_figures_tables_clean_v4_no_green(user_params)
% =========================================================================
%  PAPER REPRODUCIBILITY SCRIPT  --  FIGURES 8 and 9
%
%  Monti, Diele, Marangi,
%  "Matrix-oriented splitting methods for discrete Turing instability in
%   the Gierer-Meinhardt model" (preprint, 2026).
%  Code: https://github.com/CnrIacBaGit/discrete_Turing
%
%  WHAT THIS FILE PRODUCES
%  -----------------------
%  The EX-S FIXED-MESH region maps of Section 7.3.2:
%
%    * Figure 8 : Example 1 (Turing-STABLE benchmark), five EX-S families on
%                 the rows, decreasing ht = 0.67, 0.5, 0.4, 0.1, 0.05 on the
%                 columns; per-column a-window as in the IE-S Figure 4.
%
%    * Figure 9 : Example 2 (genuine Turing benchmark), same five families,
%                 decreasing ht = 0.2, 0.15, 0.1, 0.05; fixed (a,b)-window
%                 matching the IE-S Figure 5.
%  COLOUR CONVENTION : identical to Table 8 (see the Figure 4/5 header).
%    Black = continuous Turing boundary, red = discrete Turing boundary,
%    crosses = continuous Turing region, yellow dot = (a0,b0),
%    white = homogeneous-mode inadmissibility (excluded from the comparison).
%
%  BENCHMARK PARAMETERS (Eqs. 4.12-4.13)
%    Example 1: Du=1, Dv=12,  gamma=10, c=0.4, (a0,b0)=(2,0.15)
%    Example 2: Du=1, Dv=160, gamma=5,  c=1.0, (a0,b0)=(0.6933,2)

    if nargin < 1 || isempty(user_params)
        user_params = struct();
    end

    p = default_options();
    p = merge_structs(p,user_params);
    benchmarks = normalize_benchmark_list(p.benchmarks);
    methods = ex_methods();

    ensure_dir(p.output_dir);

    out = struct();
    out.options = p;
    out.methods = methods;
    out.benchmarks = benchmarks;

    fprintf('\n============================================================\n');
    fprintf('Clean EX--S generator: Figures 8--9 and Table 8\n');
    fprintf('Output directory: %s\n', p.output_dir);
    fprintf('============================================================\n');

    % ------------------------------------------------------------------
    % Figures 8--9: by-method region maps across decreasing h_t.
    % ------------------------------------------------------------------
    for ib = 1:numel(benchmarks)
        b = benchmark_options(benchmarks{ib},p);
        mu = neumann_modes_ecdf(b.Nx,b.Ny,b.lx,b.ly,p.max_modes);

        fprintf('\nFigure %d / %s: h ~= %.4g, retained modes = %d\n', ...
            b.figure_number,b.paper_label,b.h,numel(mu));

        [fig_records, fig_handle] = make_region_map_grid_EXS(b,mu,methods,p);
        out.(matlab.lang.makeValidName(b.name)).figure_records = fig_records;
        out.(matlab.lang.makeValidName(b.name)).h = b.h;
        out.(matlab.lang.makeValidName(b.name)).modes = mu;

        if p.close_figures_after_saving && isgraphics(fig_handle)
            close(fig_handle);
        end
    end

    % ------------------------------------------------------------------
    % Optional Figure 11: green coverage G^S(h_t) for the EX--S family.
    % Disabled by default in this version.
    % ------------------------------------------------------------------
    if p.make_green_coverage_figure
        [green_table, fig11] = make_green_coverage_figure_EXS(benchmarks,methods,p);
        out.green_coverage_table = green_table;
        if p.close_figures_after_saving && isgraphics(fig11)
            close(fig11);
        end
    end

    % ------------------------------------------------------------------
    % Table 8: static colour convention used by the region maps.
    % ------------------------------------------------------------------
    if p.write_table8_latex
        write_table8_colour_convention(p.output_dir);
    end

    fprintf('\nDone.\n');
end

% ======================================================================
function p = default_options()
    p = struct();

    p.benchmarks = {'imex_spurious','iease_spurious'};
    p.output_dir = 'Figures_gm';

    % Fixed mesh used in Sec. 7.3.2.
    p.target_h = 0.1;
    p.max_modes = 500;

    % Map resolution. 201 reproduces the visual density used in the
    % original script; reduce it only for quick tests.
    p.map_n_ab = 201;

    % Green-coverage resolution. It is lower than the map resolution because
    % Green coverage, disabled by default, requires many h_t values; increase to 201 if
    % desired.
    p.green_n_ab = 121;
    p.green_ht_list = sort(unique([logspace(log10(0.5),log10(1e-2),25), ...
                                   0.2,0.1,0.05,0.02]),'descend');

    % Visual options shared by Figures 8--9.
    p.show_continuous_region_dots = true;
    p.continuous_dot_stride = 6;
    p.continuous_dot_color = [0.15 0.15 0.15];
    p.continuous_dot_size = 4;
    p.show_legend = true;

    % Exports.
    p.figure_visible = 'on';       % set to 'off' for batch runs
    p.save_fig = true;
    p.save_png = true;
    p.close_figures_after_saving = false;

    % Tables / data files.
    % Green-coverage outputs are disabled by default because they are not
    % needed when regenerating only the EX--S parameter-plane maps.
    p.make_green_coverage_figure = false;
    p.write_green_coverage_csv = false;
    p.write_green_coverage_tex = false;
    p.write_table8_latex = true;
end

% ======================================================================
function methods = ex_methods()
    methods = struct([]);

    methods(1).id = 'EX-EE';
    methods(1).label = 'EX--EE';
    methods(1).family = 'EE';
    methods(1).color = [0.00 0.35 0.80];
    methods(1).marker = 'o';

    methods(2).id = 'EX-SE';
    methods(2).label = 'EX--SE/PE';
    methods(2).family = 'SE/PE';
    methods(2).color = [0.00 0.55 0.20];
    methods(2).marker = 's';

    methods(3).id = 'EX-EVSE';
    methods(3).label = 'EX--EVSE/EVPE';
    methods(3).family = 'EVSE/EVPE';
    methods(3).color = [0.50 0.00 0.70];
    methods(3).marker = '^';

    methods(4).id = 'EX-ASE';
    methods(4).label = 'EX--ASE/APE';
    methods(4).family = 'ASE/APE';
    methods(4).color = [0.95 0.45 0.00];
    methods(4).marker = 'd';

    methods(5).id = 'EX-EVASE';
    methods(5).label = 'EX--EVASE/EVAPE';
    methods(5).family = 'EVASE/EVAPE';
    methods(5).color = [0.65 0.00 0.25];
    methods(5).marker = 'v';
end

% ======================================================================
function b = benchmark_options(name,p)
    name = char(name);
    b = struct();
    b.name = name;

    switch lower(name)
        case 'imex_spurious'
            % Example 1 in the paper: continuous Turing-stable benchmark.
            b.figure_number = 8;
            b.paper_label = 'Example 1: Turing-stable benchmark';
            b.short_label = 'Example 1';
            b.lx = 20.0;
            b.ly = 20.0;
            b.Du = 1.0;
            b.Dv = 12.0;
            b.c = 0.4;
            b.gamma = 10.0;
            b.a0 = 2.0;
            b.b0 = 0.15;
            b.ht_list = [0.67,0.5,0.4,0.1,0.05];
            b.windows = { ...
                [0.001 3.0 0.05 0.60], ...
                [0.001 3.0 0.05 0.60], ...
                [0.000 0.5 0.05 0.60], ...
                [0.000 0.2 0.05 0.60], ...
                [0.000 0.2 0.05 0.60]};
            b.green_window = [0.001 2.20 0.05 0.60];
            b.map_basename = 'gm_EXS_figure8_example1_maps';

        case 'iease_spurious'
            % Example 2 in the paper: genuine continuous Turing regime.
            b.figure_number = 9;
            b.paper_label = 'Example 2: genuine continuous Turing benchmark';
            b.short_label = 'Example 2';
            b.lx = 15.0;
            b.ly = 15.0;
            b.Du = 1.0;
            b.Dv = 160.0;
            b.c = 1.0;
            b.gamma = 5.0;
            b.a0 = 0.6933;
            b.b0 = 2.0;
            b.ht_list = [0.2,0.15,0.1,0.05];
            w = [0.10 2.00 0.90 2.80];
            b.windows = {w,w,w,w};
            b.green_window = w;
            b.map_basename = 'gm_EXS_figure9_example2_maps';

        otherwise
            error('Unknown benchmark "%s".',name);
    end

    b.Nx = round(b.lx/p.target_h) - 1;
    b.Ny = round(b.ly/p.target_h) - 1;
    b.h = b.lx/(b.Nx + 1);
end

% ======================================================================
function [records,fig] = make_region_map_grid_EXS(b,mu,methods,p)
    ht_list = b.ht_list(:).';
    n_rows = numel(methods);
    n_cols = numel(ht_list);

    total_w = 1200;  % shared total width (same for Fig. 8 and 9) -> equal size at \textwidth
    cell_h  = 240;   % shared cell height
    fig = figure('Name',sprintf('Figure %d: EX--S maps, %s',b.figure_number,b.short_label), ...
        'Color','w','Visible',p.figure_visible, ...
        'Position',[20 30 total_w cell_h*n_rows]);
    tl = tiledlayout(n_rows,n_cols,'Padding','compact','TileSpacing','compact');

    records = {'Benchmark','Method','h_t','a_min','a_max','b_min','b_max', ...
               'grey','green','orange','blue','white'};

    last_ax = [];
    has_cont_boundary = false;
    has_disc_boundary = false;
    has_cont_region = false;
    has_example_point = false;

    for ir = 1:n_rows
        method = methods(ir);
        for ic = 1:n_cols
            ht = ht_list(ic);
            win = b.windows{min(ic,numel(b.windows))};

            a = linspace(win(1),win(2),p.map_n_ab);
            bb = linspace(win(3),win(4),p.map_n_ab);
            [A,B] = meshgrid(a,bb(:));

            [kinetic_stable,continuous_turing] = continuous_masks_gm(A,B,b);
            hom_stable = homogeneous_stable_EXS(method.id,ht,A,B,b);
            discrete_turing = discrete_turing_EXS(method.id,ht,mu,A,B,b) & hom_stable;
            region = classify_region_map(continuous_turing,discrete_turing,kinetic_stable,hom_stable);

            records(end+1,:) = [{b.name,method.label,ht,win(1),win(2),win(3),win(4)}, ...
                                num2cell(region_counts(region))]; %#ok<AGROW>

            ax = nexttile(tl);
            last_ax = ax;
            imagesc(ax,a,bb,region);
            set(ax,'YDir','normal','FontSize',8,'Box','on','Layer','top');
            xlim(ax,[win(1) win(2)]);
            ylim(ax,[win(3) win(4)]);
            colormap(ax,region_colormap());
            caxis(ax,[0 4]);
            xlabel(ax,'a');
            if ic == 1
                ylabel(ax,sprintf('%s\nb',method.label),'FontWeight','bold','Interpreter','none');
            else
                ylabel(ax,'b');
            end

            hold(ax,'on');

            if p.show_continuous_region_dots
                dot_mask = downsample_mask(continuous_turing,p.continuous_dot_stride);
                if any(dot_mask(:))
                    [Xg,Yg] = meshgrid(a,bb);
                    hp = plot(ax,Xg(dot_mask),Yg(dot_mask),'x', ...
                        'Color',p.continuous_dot_color, ...
                        'MarkerSize',p.continuous_dot_size, ...
                        'LineWidth',0.55, ...
                        'HandleVisibility','off');
                    if isgraphics(hp)
                        has_cont_region = true;
                    end
                end
            end

            [hC,okC] = safe_logical_contour(ax,a,bb,continuous_turing,'-',1.8,[0 0 0]);
            if okC
                has_cont_boundary = true;
                set(hC,'HandleVisibility','off');
            end

            [hD,okD] = safe_logical_contour(ax,a,bb,discrete_turing,'-',2.0,[0.90 0.10 0.10]);
            if okD
                has_disc_boundary = true;
                set(hD,'HandleVisibility','off');
            end

            if b.a0 >= win(1) && b.a0 <= win(2) && b.b0 >= win(3) && b.b0 <= win(4)
                hp = plot(ax,b.a0,b.b0,'ko','MarkerFaceColor','y','MarkerSize',4, ...
                    'HandleVisibility','off');
                if isgraphics(hp)
                    has_example_point = true;
                end
            end

            hold(ax,'off');

            if ir == 1
                title(ax,sprintf('h_t = %.3g',ht),'FontSize',10,'FontWeight','bold','Interpreter','none');
            end
        end
    end

    sgtitle(tl,sprintf('EX--S fixed-mesh region maps, %s, h = %.3g', ...
        b.paper_label,b.h),'FontSize',13,'FontWeight','bold');

    if p.show_legend && ~isempty(last_ax) && isgraphics(last_ax)
        add_region_legend(tl,last_ax,has_cont_boundary,has_disc_boundary,has_cont_region,has_example_point,p);
    end

    save_figure_multiple_formats(fig,b.map_basename,p.output_dir,p);

    % Counts are not used in the paper text, but they are light and useful
    % to verify that the generated maps are stable after code changes.
    write_cell_csv(fullfile(p.output_dir,[b.map_basename '_region_counts.csv']),records);
end

% ======================================================================
function [green_table,fig] = make_green_coverage_figure_EXS(benchmarks,methods,p)
    ht_values = p.green_ht_list(:).';
    n_bench = numel(benchmarks);
    green_table = {'Benchmark','Method','h_t','G'};

    fig = figure('Name','Figure 11: EX--S green coverage', ...
        'Color','w','Visible',p.figure_visible,'Position',[80 80 1200 470]);
    tl = tiledlayout(1,n_bench,'Padding','compact','TileSpacing','compact');

    for ib = 1:n_bench
        b = benchmark_options(benchmarks{ib},p);
        mu = neumann_modes_ecdf(b.Nx,b.Ny,b.lx,b.ly,p.max_modes);

        win = b.green_window;
        a = linspace(win(1),win(2),p.green_n_ab);
        bb = linspace(win(3),win(4),p.green_n_ab);
        [A,B] = meshgrid(a,bb(:));
        [~,continuous_turing] = continuous_masks_gm(A,B,b);
        cont_area = nnz(continuous_turing);

        ax = nexttile(tl);
        hold(ax,'on');

        for im = 1:numel(methods)
            method = methods(im);
            G = nan(size(ht_values));

            for jt = 1:numel(ht_values)
                ht = ht_values(jt);
                hom_stable = homogeneous_stable_EXS(method.id,ht,A,B,b);
                discrete_turing = discrete_turing_EXS(method.id,ht,mu,A,B,b) & hom_stable;

                if cont_area > 0
                    G(jt) = nnz(continuous_turing & discrete_turing)/cont_area;
                end

                green_table(end+1,:) = {b.name,method.label,ht,G(jt)}; %#ok<AGROW>
            end

            plot(ax,ht_values,G,'-','Color',method.color,'LineWidth',1.8, ...
                'Marker',method.marker,'MarkerSize',4,'DisplayName',method.label);
        end

        % MATLAB requires XTick values to be in increasing numerical order,
        % even when the axis direction is reversed.
        set(ax,'XScale','log','XDir','reverse','YLim',[0 1.02], ...
            'XTick',[0.01 0.02 0.05 0.1 0.2 0.5], ...
            'XTickLabel',{'10^{-2}','0.02','0.05','0.1','0.2','0.5'}, ...
            'Box','on','FontSize',10);
        grid(ax,'on');
        xlabel(ax,'h_t');
        ylabel(ax,'G^S(h_t)');
        title(ax,sprintf('%s: green coverage',b.paper_label),'Interpreter','none','FontWeight','bold');

        if ib == n_bench
            legend(ax,'Location','southoutside','Orientation','horizontal','Interpreter','none');
        end
        hold(ax,'off');
    end

    sgtitle(tl,'EX--S methods: green coverage','FontWeight','bold');
    save_figure_multiple_formats(fig,'gm_EXS_figure11_green_coverage',p.output_dir,p);

    if p.write_green_coverage_csv
        write_cell_csv(fullfile(p.output_dir,'gm_EXS_figure11_green_coverage_values.csv'),green_table);
    end
    if p.write_green_coverage_tex
        write_green_coverage_tex(fullfile(p.output_dir,'gm_EXS_figure11_green_coverage_rows.tex'),green_table);
    end
end

% ======================================================================
% --- CONTINUOUS masks (Sec. 4, Eq. 4.7) ---------------------------------
% kinetic_stable: tr(J*)<0 & det(J*)>0. continuous_turing additionally
% requires m = Du*gv+Dv*fu > 0 and m^2 > 4*Du*Dv*det(J*).
function [kinetic_stable,continuous_turing] = continuous_masks_gm(A,B,b)
    [fu,fv,gu,gv] = gm_jacobian_arrays(A,B,b.c,b.gamma);

    trJ = fu + gv;
    detJ = fu.*gv - fv.*gu;
    m = b.Du*gv + b.Dv*fu;

    kinetic_stable = (trJ < 0) & (detJ > 0);
    continuous_turing = kinetic_stable & (m > 0) & (m.^2 > 4*b.Du*b.Dv*detJ);
end

% ======================================================================
% --- Homogeneous-mode admissibility at mu=0 (Jury J1,J2,J3 > 0) ---------
% At mu=0 the diffusion factors are 1, so G_ht(0)=A^S; equivalent to
% 0 < ht < h_hom. White cells in the maps = this test fails.
function hom_stable = homogeneous_stable_EXS(method_id,ht,A,B,b)
    [fu,fv,gu,gv] = gm_jacobian_arrays(A,B,b.c,b.gamma);
    rtype = reaction_type_from_method(method_id);
    [a11,a12,a21,a22,valid] = reaction_amplification_jacobian(rtype,ht,fu,fv,gu,gv);

    tau = a11 + a22;
    delta = a11.*a22 - a12.*a21;

    J1 = 1 - tau + delta;
    J2 = 1 + tau + delta;
    J3 = 1 - delta;

    hom_stable = valid & (J1 > 0) & (J2 > 0) & (J3 > 0);
end

% ======================================================================
% --- EX-S fully discrete Turing region (Eq. 7.5, MESH-DEPENDENT) --------
% Scan the retained modes mu: form G_ht(mu)=diag(exp(-ht*Du*mu),
% exp(-ht*Dv*mu))*A^S and flag the point if ANY Jury condition J1,J2,J3 is
% violated for some mu>0. Early-exit once every valid point is flagged.
function disc_turing = discrete_turing_EXS(method_id,ht,mu,A,B,b)
    [fu,fv,gu,gv] = gm_jacobian_arrays(A,B,b.c,b.gamma);
    rtype = reaction_type_from_method(method_id);
    [a11,a12,a21,a22,valid] = reaction_amplification_jacobian(rtype,ht,fu,fv,gu,gv);

    detA = a11.*a22 - a12.*a21;
    unstable = false(size(A));

    for k = 1:numel(mu)
        muk = mu(k);
        bu = exp(-ht*b.Du*muk);
        bv = exp(-ht*b.Dv*muk);

        tau = bu.*a11 + bv.*a22;
        delta = (bu*bv).*detA;

        J1 = 1 - tau + delta;
        J2 = 1 + tau + delta;
        J3 = 1 - delta;

        unstable = unstable | (valid & ((J1 <= 0) | (J2 <= 0) | (J3 <= 0)));
        if all(unstable(:) | ~valid(:))
            break;
        end
    end

    disc_turing = unstable;
end

% ======================================================================
function [fu,fv,gu,gv] = gm_jacobian_arrays(A,B,c,gamma)
    fu = gamma*c.*(B - A)./(A + B);
    fv = -gamma*c^2.*B.^2./((A + B).^2);
    gu = 2*gamma.*(A + B)./c;
    gv = -gamma.*B;
end

% ======================================================================
function [a11,a12,a21,a22,valid] = reaction_amplification_jacobian(rtype,ht,fu,fv,gu,gv)
    valid = true(size(fu));

    % Poisson variants have the same linearization as the corresponding
    % symplectic variants; here only the five representatives are used.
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
            error('Unknown reaction type "%s".',rtype);
    end

    a11(~valid) = NaN;
    a12(~valid) = NaN;
    a21(~valid) = NaN;
    a22(~valid) = NaN;
end

% ======================================================================
function rtype = reaction_type_from_method(method_id)
    method_id = char(method_id);
    if strncmp(method_id,'EX-',3)
        rtype = method_id(4:end);
    else
        rtype = method_id;
    end
end

% ======================================================================
% --- Retained positive 2D ECDF Neumann modes (h ~ 0.1, first M=500) ------
function mu = neumann_modes_ecdf(Nx,Ny,lx,ly,max_modes)
    % Positive two-dimensional Neumann modes for the ECDF finite-difference
    % Laplacian used in the paper.  The 1D matrix is tridiag(1,-2,1) with
    % boundary corrections turning the first and last diagonal entries into
    % -1, corresponding to homogeneous Neumann conditions.

    hx = lx/(Nx + 1);
    hy = ly/(Ny + 1);

    Tx = neumann_1d_matrix(Nx)/(hx^2);
    Ty = neumann_1d_matrix(Ny)/(hy^2);

    mux = sort(max(0,-eig(full(Tx))));
    muy = sort(max(0,-eig(full(Ty))));

    MU = mux(:) + muy(:).';
    mu = sort(MU(:));
    mu = mu(mu > 1e-12);

    if nargin >= 5 && ~isempty(max_modes)
        mu = mu(1:min(max_modes,numel(mu)));
    end
end

% ======================================================================
function T = neumann_1d_matrix(N)
    e = ones(N,1);
    T = spdiags([e -2*e e],[-1 0 1],N,N);
    T(1,1) = -1;
    T(N,N) = -1;
end

% ======================================================================
% --- TABLE 8 COLOUR CODE -------------------------------------------------
% green correct / orange spurious / blue suppressed / gray agreement /
% white homogeneous-mode inadmissible (excluded from the comparison).
function region = classify_region_map(cont_mask,disc_mask,kinetic_stable,hom_stable) %#ok<INUSD>
    % Old paper/code convention:
    % 0 grey   : neither continuous nor discrete Turing, with stable
    %            homogeneous discrete mode;
    % 1 green  : continuous and fully discrete Turing;
    % 2 orange : discrete Turing but not continuous;
    % 3 blue   : continuous Turing but not discrete;
    % 4 white  : homogeneous-mode inadmissible for the selected scheme.
    %
    % The kinetic_stable input is intentionally ignored here, so that the
    % white class has the same meaning as in the original code.

    if nargin < 4 || isempty(hom_stable)
        hom_stable = true(size(cont_mask));
    end

    region = zeros(size(cont_mask));
    valid = hom_stable;

    region(valid &  cont_mask &  disc_mask) = 1;
    region(valid & ~cont_mask &  disc_mask) = 2;
    region(valid &  cont_mask & ~disc_mask) = 3;
    region(~valid) = 4;
end

% ======================================================================
function counts = region_counts(region)
    counts = zeros(1,5);
    for k = 0:4
        counts(k+1) = nnz(region == k);
    end
end

% ======================================================================
function mask_ds = downsample_mask(mask,stride)
    stride = max(1,round(stride));
    mask_ds = false(size(mask));
    mask_ds(1:stride:end,1:stride:end) = mask(1:stride:end,1:stride:end);
end

% ======================================================================
function cmap = region_colormap()
    cmap = [0.85 0.85 0.85; ...  % grey
            0.00 0.70 0.00; ...  % green
            1.00 0.55 0.00; ...  % orange
            0.20 0.40 0.85; ...  % blue
            1.00 1.00 1.00];     % white
end

% ======================================================================
function [h,ok] = safe_logical_contour(ax,a,b,mask,line_style,line_width,line_color)
    h = [];
    ok = false;
    if isempty(mask)
        return;
    end

    Z = double(mask);
    finiteZ = Z(isfinite(Z));
    if isempty(finiteZ) || min(finiteZ) == max(finiteZ)
        return;
    end

    try
        [~,h] = contour(ax,a,b,Z,[0.5 0.5],line_style, ...
            'LineWidth',line_width,'LineColor',line_color);
        ok = ~isempty(h) && isgraphics(h);
    catch
        h = [];
        ok = false;
    end
end

% ======================================================================
function add_region_legend(tl,ax,has_cont_boundary,has_disc_boundary,has_cont_region,has_example_point,p)
    hold(ax,'on');
    handles = [];
    labels = {};

    if has_cont_boundary
        h = plot(ax,nan,nan,'k-','LineWidth',1.8);
        handles(end+1) = h; %#ok<AGROW>
        labels{end+1} = 'continuous Turing boundary'; %#ok<AGROW>
    end
    if has_disc_boundary
        h = plot(ax,nan,nan,'-','LineWidth',2.0,'Color',[0.90 0.10 0.10]);
        handles(end+1) = h; %#ok<AGROW>
        labels{end+1} = 'discrete Turing boundary'; %#ok<AGROW>
    end
    if has_cont_region
        h = plot(ax,nan,nan,'x','Color',p.continuous_dot_color,'LineWidth',0.8,'MarkerSize',6);
        handles(end+1) = h; %#ok<AGROW>
        labels{end+1} = 'continuous Turing region'; %#ok<AGROW>
    end
    if has_example_point
        h = plot(ax,nan,nan,'ko','MarkerFaceColor','y','MarkerSize',5);
        handles(end+1) = h; %#ok<AGROW>
        labels{end+1} = 'example parameters (a0,b0)'; %#ok<AGROW>
    end

    if ~isempty(handles)
        % Anchor the legend to the tiled layout so it is centred under the
        % whole grid, with all entries on a single horizontal row.
        if ~isempty(tl) && isgraphics(tl)
            lgd = legend(ax,handles,labels,'Interpreter','none','FontSize',10);
            lgd.Layout.Tile = 'south';
        else
            lgd = legend(ax,handles,labels,'Interpreter','none','FontSize',10,'Location','southoutside');
        end
        lgd.Orientation = 'horizontal';
        lgd.NumColumns = numel(handles);
        lgd.Box = 'on';
    end
    hold(ax,'off');
end

% ======================================================================
function save_figure_multiple_formats(fig,basename,output_dir,p)
    ensure_dir(output_dir);
    drawnow;
    set(fig,'PaperPositionMode','auto');

    if p.save_fig
        fig_file = fullfile(output_dir,[basename '.fig']);
        try
            savefig(fig,fig_file);
            fprintf('  Saved: %s\n',fig_file);
        catch ME
            warning('Could not save FIG %s: %s',fig_file,ME.message);
        end
    end

    if p.save_png
        png_file = fullfile(output_dir,[basename '.png']);
        try
            if exist('exportgraphics','file') == 2
                exportgraphics(fig,png_file,'Resolution',300,'BackgroundColor','white');
            else
                print(fig,png_file,'-djpeg','-r300');
            end
            fprintf('  Saved: %s\n',png_file);
        catch ME
            warning('Could not save png %s: %s',png_file,ME.message);
        end
    end

    % Flush the graphics event queue so the figure windows stay interactive
    % after exportgraphics/print.
    figure(fig);
    drawnow;
end

% ======================================================================
function write_cell_csv(filename,C)
    fid = fopen(filename,'w');
    if fid < 0
        warning('Could not open %s for writing.',filename);
        return;
    end

    for i = 1:size(C,1)
        for j = 1:size(C,2)
            if j > 1
                fprintf(fid,',');
            end
            val = C{i,j};
            if isnumeric(val)
                if isfinite(val)
                    fprintf(fid,'%.15g',val);
                else
                    fprintf(fid,'NaN');
                end
            else
                txt = char(val);
                txt = strrep(txt,'"','""');
                fprintf(fid,'"%s"',txt);
            end
        end
        fprintf(fid,'\n');
    end
    fclose(fid);
    fprintf('  Saved: %s\n',filename);
end

% ======================================================================
function write_green_coverage_tex(filename,T)
    fid = fopen(filename,'w');
    if fid < 0
        warning('Could not open %s for writing.',filename);
        return;
    end

    fprintf(fid,'%% Rows generated by gm_EXS_figures_tables_clean.m\n');
    fprintf(fid,'%% Benchmark & Method & h_t & G^S(h_t) \\\\ \n');
    for k = 2:size(T,1)
        bench = benchmark_tex_label(T{k,1});
        method = T{k,2};
        ht = T{k,3};
        G = T{k,4};
        fprintf(fid,'%s & %s & $%s$ & %.4f \\\\ \n',bench,method,sci_latex(ht),G);
    end
    fclose(fid);
    fprintf('  Saved: %s\n',filename);
end

% ======================================================================
function write_table8_colour_convention(output_dir)
    filename = fullfile(output_dir,'table8_region_colour_convention.tex');
    fid = fopen(filename,'w');
    if fid < 0
        warning('Could not open %s for writing.',filename);
        return;
    end

    fprintf(fid,'%% Table 8 colour convention for the parameter-plane region maps.\n');
    fprintf(fid,'\\begin{tabular}{llll}\n');
    fprintf(fid,'\\toprule\n');
    fprintf(fid,'Colour & Continuous & Discrete & Meaning \\\\ \n');
    fprintf(fid,'\\midrule\n');
    fprintf(fid,'Green  & Turing            & Turing            & Correct detection \\\\ \n');
    fprintf(fid,'Orange & non-Turing        & Turing            & Spurious discrete instability \\\\ \n');
    fprintf(fid,'Blue   & Turing            & non-Turing        & Suppression of a continuous instability \\\\ \n');
    fprintf(fid,'Grey   & stable non-Turing & stable non-Turing & Correct agreement in the stable non-Turing regime \\\\ \n');
    fprintf(fid,'White  & outside domain    & --                & Kinetic instability or homogeneous-mode inadmissibility \\\\ \n');
    fprintf(fid,'\\bottomrule\n');
    fprintf(fid,'\\end{tabular}\n');
    fclose(fid);
    fprintf('  Saved: %s\n',filename);
end

% ======================================================================
function label = benchmark_tex_label(bench)
    switch char(bench)
        case 'imex_spurious'
            label = 'Example 1';
        case 'iease_spurious'
            label = 'Example 2';
        otherwise
            label = strrep(char(bench),'_','\_');
    end
end

% ======================================================================
function s = sci_latex(x)
    if ~isfinite(x)
        s = '\mathrm{n/a}';
        return;
    end
    if x == 0
        s = '0';
        return;
    end
    e = floor(log10(abs(x)));
    m = x/10^e;
    if abs(e) <= 1
        s = sprintf('%.3g',x);
    else
        s = sprintf('%.2f\\times 10^{%d}',m,e);
    end
end

% ======================================================================
function s = merge_structs(s,user)
    if isempty(user)
        return;
    end
    fields = fieldnames(user);
    for k = 1:numel(fields)
        s.(fields{k}) = user.(fields{k});
    end
end

% ======================================================================
function benchmarks = normalize_benchmark_list(x)
    if ischar(x)
        if strcmpi(x,'both')
            benchmarks = {'imex_spurious','iease_spurious'};
        else
            benchmarks = {x};
        end
    elseif isstring(x)
        if isscalar(x)
            benchmarks = normalize_benchmark_list(char(x));
        else
            benchmarks = cellstr(x);
        end
    elseif iscell(x)
        benchmarks = x;
    else
        error('benchmarks must be a char, string, or cell array of chars.');
    end
end

% ======================================================================
function ensure_dir(folder)
    if ~exist(folder,'dir')
        mkdir(folder);
    end
end
