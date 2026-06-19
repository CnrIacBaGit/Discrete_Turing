function out = gierer_meinhardt_IE_S_figures_45(user_params)
% =========================================================================
%  PAPER REPRODUCIBILITY SCRIPT  --  FIGURES 4 and 5
%  WHAT THIS FILE PRODUCES
%  -----------------------
%  Two parameter-plane ("region map") figures for the IE-S family
%  (implicit-Euler diffusion + a local reaction map S):
%
%    * Figure 4 -> region_maps_example1_IE_bymethod_all
%        Example 1 (Turing-STABLE benchmark, Sec. 4.2.1), all five IE-S
%        families on the rows, decreasing time steps ht = 0.67, 0.5, 0.4,
%        0.1, 0.05 on the columns. The a-window widens/zooms by column,
%        the b-window is fixed.
%
%    * Figure 5 -> region_maps_example2_IE_bymethod
%        Example 2 (genuine continuous Turing benchmark, Sec. 4.2.2), same
%        five families on the rows, decreasing ht = 0.2, 0.15, 0.1, 0.05.
%        The (a,b)-window is fixed across all panels.
%
%  COLOUR CONVENTION (Table 8 of the paper)
%  ----------------------------------------
%     green  : continuous Turing AND discrete Turing      (correct detection)
%     orange : NOT continuous Turing BUT discrete Turing   (spurious J2 instab.)
%     blue   : continuous Turing BUT NOT discrete Turing   (suppression)
%     gray   : neither                                     (correct agreement)
%     white  : homogeneous-mode inadmissible (0<ht<h_hom violated) for the
%              selected scheme and time step  -> NOT part of the comparison.
%  Black curve = continuous Turing boundary; red curve = discrete Turing
%  boundary; crosses = continuous Turing region; yellow dot = (a0,b0).
%
%  FAMILIES (rows). Poisson variants PE/APE/EVPE/EVAPE share the linearized
%  reaction Jacobian of SE/ASE/EVSE/EVASE, hence "SE/PE" etc.; only one
%  representative per equivalence class is computed.
%
%  BENCHMARK PARAMETERS (Eqs. 4.12-4.13)
%    Example 1: Du=1,  Dv=12,  gamma=10, c=0.4, (a1,b1)=(2, 0.15)
%    Example 2: Du=1,  Dv=160, gamma=5,  c=1.0, (a2,b2)=(0.6933,2)
% =========================================================================
if nargin < 1
    user_params = struct();
end

p = default_parameters();
p = merge_structs(p,user_params);

if ~exist(p.output_dir,'dir')
    mkdir(p.output_dir);
end

out = struct();
out.params = p;

% Original SECOND figure.
out.figure_example2_all_methods = make_IE_figure5_by_method(p);

% Original FOURTH figure.
out.figure_example1_all_methods = make_IE_example1_by_method_all(p);

out.output_files = { ...
    fullfile(p.output_dir,'region_maps_example2_IE_bymethod'), ...
    fullfile(p.output_dir,'region_maps_example1_IE_bymethod_all')};

fprintf('\nCompleted selected IE--S figures.\n');
end

% ========================================================================
function p = default_parameters()
p = struct();

p.output_dir = fullfile(pwd,'Figures_gm');

% Boundary overlays.
p.show_continuous_boundaries = true;
p.show_discrete_turing_boundary = true;
p.show_boundary_legend = true;

% Sparse markers on the continuous Turing region.
p.show_continuous_turing_dots = true;
p.continuous_turing_dot_stride = 6;
p.continuous_turing_dot_size = 16;
p.continuous_turing_dot_color = [0.15 0.15 0.15];
p.continuous_turing_dot_alpha = 0.22;

% Grid resolution.
p.n_a = 301;
p.n_b = 301;

% Export options.
% p.save_pdf = true;
p.save_png = true;
p.save_fig = true;
end

% ========================================================================
function fig = make_IE_figure5_by_method(p)
% Original SECOND figure.
%
% Example 2:
%   Rows    = all five IE--S methods.
%   Columns = decreasing time steps h_t = 0.2, 0.15, 0.1, 0.05.
%   Fixed (a,b)-window in all panels.

Du = 1.0;  Dv = 160.0;  gamma = 5.0;  c = 1.0;
a0 = 0.6933;  b0 = 2.0;

ht_list = [0.2, 0.15, 0.1, 0.05];

a_window = [0.10 2.00];
b_window = [0.90 2.80];

row_compute = {'IE-EE','IE-SE','IE-EVSE','IE-ASE','IE-EVASE'};
row_label   = {'IE--EE (IMEX)','IE--SE/PE','IE--EVSE/EVPE', ...
    'IE--ASE/APE','IE--EVASE/EVAPE'};

n_ht  = numel(ht_list);
n_row = numel(row_compute);

a_vals = linspace(a_window(1),a_window(2),p.n_a);
b_vals = linspace(b_window(1),b_window(2),p.n_b);
[Agrid,Bgrid] = meshgrid(a_vals,b_vals(:));

[~,continuous_mask,~] = build_continuous_masks_gm(Agrid,Bgrid,Du,Dv,c,gamma);

total_w = 1200;  % shared total width (same in both figures) -> equal size at \textwidth
cell_h  = 240;   % shared cell height
fig = figure('Name','Example 2: IE--S maps by method across h_t', ...
    'Color','w','Position',[20 30 total_w cell_h*n_row]);

tl = tiledlayout(n_row,n_ht,'Padding','compact','TileSpacing','compact');

has_cont_boundary = false;
has_disc_boundary = false;
has_cont_region   = false;
has_example_point = false;
last_ax = [];

for ir = 1:n_row
    method = row_compute{ir};

    for ic = 1:n_ht
        ht = ht_list(ic);

        alg = IE_algebraic_turing_mask_gm(method,ht,Agrid,Bgrid,c,gamma,Du,Dv);
        region = classify_region_map(continuous_mask,alg.discrete_turing,alg.homogeneous_stable);

        ax = nexttile(tl);
        last_ax = ax;

        imagesc(ax,a_vals,b_vals,region);
        set(ax,'YDir','normal','FontSize',8,'Box','on','Layer','top');
        xlabel(ax,'a');

        if ic == 1
            ylabel(ax,sprintf('%s\nb',row_label{ir}), ...
                'FontWeight','bold','Interpreter','none');
        else
            ylabel(ax,'b');
        end

        xlim(ax,a_window);
        ylim(ax,b_window);
        colormap(ax,region_colormap());
        caxis(ax,[0 4]);

        hold(ax,'on');

        if p.show_continuous_turing_dots
            mask_ds = downsample_mask(continuous_mask,p.continuous_turing_dot_stride);
            if any(mask_ds(:))
                [Xg,Yg] = meshgrid(a_vals,b_vals);
                hs = scatter(ax,Xg(mask_ds),Yg(mask_ds), ...
                    p.continuous_turing_dot_size, ...
                    p.continuous_turing_dot_color,'x', ...
                    'LineWidth',0.55, ...
                    'MarkerEdgeAlpha',p.continuous_turing_dot_alpha, ...
                    'HandleVisibility','off');
                if isgraphics(hs)
                    has_cont_region = true;
                end
            end
        end

        if p.show_continuous_boundaries
            [hT,okT] = safe_logical_contour(ax,a_vals,b_vals,continuous_mask, ...
                '-',1.8,[0 0 0]);
            if okT
                has_cont_boundary = true;
                set(hT,'HandleVisibility','off');
            end
        end

        if p.show_discrete_turing_boundary
            [hDT,okDT] = safe_logical_contour(ax,a_vals,b_vals,alg.discrete_turing, ...
                '-',2.0,[0.90 0.10 0.10]);
            if okDT
                has_disc_boundary = true;
                set(hDT,'HandleVisibility','off');
            end
        end

        if a0 >= a_window(1) && a0 <= a_window(2) && ...
                b0 >= b_window(1) && b0 <= b_window(2)
            hp = plot(ax,a0,b0,'ko','MarkerFaceColor','y','MarkerSize',4, ...
                'HandleVisibility','off');
            if isgraphics(hp)
                has_example_point = true;
            end
        end

        hold(ax,'off');

        if ir == 1
            title(ax,sprintf('h_t = %.3g',ht), ...
                'FontSize',10,'FontWeight','bold','Interpreter','none');
        end
    end
end

sgtitle(tl, ...
    'Example 2: IE--S algebraic region maps for decreasing h_t (all families)', ...
    'FontWeight','bold','FontSize',13);

add_proxy_legend(tl,last_ax,p,has_cont_boundary,has_disc_boundary, ...
    has_cont_region,has_example_point,'(a2,b2)');

save_figure_multiple_formats(fig,'region_maps_example2_IE_bymethod',p.output_dir,p);
end

% ========================================================================
function fig = make_IE_example1_by_method_all(p)
% Original FOURTH figure.
%
% Example 1:
%   Rows    = all five IE--S methods.
%   Columns = decreasing time steps h_t = 0.67, 0.5, 0.4, 0.1, 0.05.
%   The a-window changes by column.

Du = 1.0;  Dv = 12.0;  gamma = 10.0;  c = 0.4;
a0 = 2.0;  b0 = 0.15;

ht_list = [0.67, 0.5, 0.4, 0.1, 0.05];

a_windows = { ...
    [0.001 3.0], ...
    [0.001 3.0], ...
    [0.0   0.5], ...
    [0.0   0.2], ...
    [0.0   0.2]};

b_window = [0.05 0.60];

row_compute = {'IE-EE','IE-SE','IE-EVSE','IE-ASE','IE-EVASE'};
row_label   = {'IE--EE (IMEX)','IE--SE/PE','IE--EVSE/EVPE', ...
    'IE--ASE/APE','IE--EVASE/EVAPE'};

n_ht  = numel(ht_list);
n_row = numel(row_compute);

total_w = 1200;  % shared total width (same in both figures) -> equal size at \textwidth
cell_h  = 240;   % shared cell height
fig = figure('Name','Example 1: IE--S maps by method across h_t (all families)', ...
    'Color','w','Position',[20 30 total_w cell_h*n_row]);

tl = tiledlayout(n_row,n_ht,'Padding','compact','TileSpacing','compact');

has_cont_boundary = false;
has_disc_boundary = false;
has_cont_region   = false;
has_example_point = false;
last_ax = [];

for ir = 1:n_row
    method = row_compute{ir};

    for ic = 1:n_ht
        ht   = ht_list(ic);
        awin = a_windows{ic};

        a_vals = linspace(awin(1),awin(2),p.n_a);
        b_vals = linspace(b_window(1),b_window(2),p.n_b);
        [Agrid,Bgrid] = meshgrid(a_vals,b_vals(:));

        [~,continuous_mask,~] = build_continuous_masks_gm(Agrid,Bgrid,Du,Dv,c,gamma);

        alg = IE_algebraic_turing_mask_gm(method,ht,Agrid,Bgrid,c,gamma,Du,Dv);
        region = classify_region_map(continuous_mask,alg.discrete_turing,alg.homogeneous_stable);

        ax = nexttile(tl);
        last_ax = ax;

        imagesc(ax,a_vals,b_vals,region);
        set(ax,'YDir','normal','FontSize',8,'Box','on','Layer','top');
        xlabel(ax,'a');

        if ic == 1
            ylabel(ax,sprintf('%s\nb',row_label{ir}), ...
                'FontWeight','bold','Interpreter','none');
        else
            ylabel(ax,'b');
        end

        xlim(ax,awin);
        ylim(ax,b_window);
        colormap(ax,region_colormap());
        caxis(ax,[0 4]);

        hold(ax,'on');

        if p.show_continuous_turing_dots
            mask_ds = downsample_mask(continuous_mask,p.continuous_turing_dot_stride);
            if any(mask_ds(:))
                [Xg,Yg] = meshgrid(a_vals,b_vals);
                hs = scatter(ax,Xg(mask_ds),Yg(mask_ds), ...
                    p.continuous_turing_dot_size, ...
                    p.continuous_turing_dot_color,'x', ...
                    'LineWidth',0.55, ...
                    'MarkerEdgeAlpha',p.continuous_turing_dot_alpha, ...
                    'HandleVisibility','off');
                if isgraphics(hs)
                    has_cont_region = true;
                end
            end
        end

        if p.show_continuous_boundaries
            [hT,okT] = safe_logical_contour(ax,a_vals,b_vals,continuous_mask, ...
                '-',1.8,[0 0 0]);
            if okT
                has_cont_boundary = true;
                set(hT,'HandleVisibility','off');
            end
        end

        if p.show_discrete_turing_boundary
            [hDT,okDT] = safe_logical_contour(ax,a_vals,b_vals,alg.discrete_turing, ...
                '-',2.0,[0.90 0.10 0.10]);
            if okDT
                has_disc_boundary = true;
                set(hDT,'HandleVisibility','off');
            end
        end

        if a0 >= awin(1) && a0 <= awin(2) && ...
                b0 >= b_window(1) && b0 <= b_window(2)
            hp = plot(ax,a0,b0,'ko','MarkerFaceColor','y','MarkerSize',4, ...
                'HandleVisibility','off');
            if isgraphics(hp)
                has_example_point = true;
            end
        end

        hold(ax,'off');

        if ir == 1
            title(ax,sprintf('h_t = %.3g',ht), ...
                'FontSize',10,'FontWeight','bold','Interpreter','none');
        end
    end
end

sgtitle(tl, ...
    'Example 1: IE--S algebraic region maps for decreasing h_t (all families)', ...
    'FontWeight','bold','FontSize',13);

add_proxy_legend(tl,last_ax,p,has_cont_boundary,has_disc_boundary, ...
    has_cont_region,has_example_point,'(a1,b1)');

save_figure_multiple_formats(fig,'region_maps_example1_IE_bymethod_all',p.output_dir,p);
end

% ========================================================================
% --- IE-S PARAMETER-ONLY TURING TEST (Proposition 5, Eq. 7.1) ------------
% Builds the linearized reaction Jacobian A^S, the homogeneous-mode mask,
% and the two quadratics P^S_sigma (sigma = -1 -> J1, sigma = +1 -> J2).
% A point is fully-discrete Turing-unstable when, for some i, B^S_sigma_i < 0
% AND Dsig_i = B^2 - 4*A*C > 0, i.e. the convex quadratic P^S dips below zero
% for some mu>0. No spatial mesh is needed (this is what makes IE-S maps
% mesh-independent).
function alg = IE_algebraic_turing_mask_gm(method,ht,A,B,c,gamma,Du,Dv)
[fu,fv,gu,gv] = gierer_meinhardt_jacobian_scalar_arrays(A,B,c,gamma);

parts = strsplit(method,'-');
if ~strcmp(parts{1},'IE')
    error('This function is only for IE--S methods.');
end

reaction_type = parts{2};

[a11,a12,a21,a22,valid] = reaction_amplification_jacobian( ...
    reaction_type,ht,fu,fv,gu,gv);

hom_stable = homogeneous_stability_from_reaction_matrix(a11,a12,a21,a22,valid);

alpha = ht*Du;
beta  = ht*Dv;
Acoef = alpha*beta;

[Bsig1,~,Dsig1] = quadratic_coefficients_for_sigma( ...
    -1,a11,a12,a21,a22,alpha,beta,Acoef);
[Bsig2,~,Dsig2] = quadratic_coefficients_for_sigma( ...
    +1,a11,a12,a21,a22,alpha,beta,Acoef);

J1_violated = hom_stable & (Bsig1 < 0) & (Dsig1 > 0);
J2_violated = hom_stable & (Bsig2 < 0) & (Dsig2 > 0);

alg = struct();
alg.homogeneous_stable = hom_stable;
alg.discrete_turing = J1_violated | J2_violated;
end

% ========================================================================
% --- Coefficients of P^S_sigma(mu) = A*mu^2 + Bsig*mu + Csig ------------
% A = alpha*beta = ht^2*Du*Dv > 0 (convex). Csig = J_i(0) > 0 under
% homogeneous-mode stability; Dsig is the discriminant B^2 - 4*A*Csig.
function [Bsig,Csig,Dsig] = quadratic_coefficients_for_sigma( ...
    sigma,a11,a12,a21,a22,alpha,beta,Acoef)

Bsig = beta.*(1 + sigma.*a11) + alpha.*(1 + sigma.*a22);
Csig = (1 + sigma.*a11).*(1 + sigma.*a22) - a12.*a21;
Dsig = Bsig.^2 - 4*Acoef.*Csig;
end

% ========================================================================
function hom_stable = homogeneous_stability_from_reaction_matrix(a11,a12,a21,a22,valid)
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
% --- CONTINUOUS Turing region C (Sec. 4, Eq. 4.7) -----------------------
% Kinetic stability: tr(J*)<0 and det(J*)>0. Turing onset: m = Du*gv+Dv*fu>0
% and m^2 - 4*Du*Dv*det(J*) > 0. Also returns the Hopf / det / Turing
% boundary curves used for the overlays.
function [stable_mask,continuous_mask,continuous_data] = build_continuous_masks_gm(A,B,Du,Dv,c,gamma) %#ok<INUSD>
[fu,fv,gu,gv] = gierer_meinhardt_jacobian_scalar_arrays(A,B,c,gamma);

T     = fu + gv;
Delta = fu.*gv - fv.*gu;
m     = Du.*gv + Dv.*fu;

stable_mask = (T < 0) & (Delta > 0);

continuous_mask = stable_mask & (m > 0) & ...
    ((m.^2 - 4*Du*Dv.*Delta) > 0);

a_H = B.*(c-B)./(B+c);

numerator   = -Du*B.^2 + Dv*c*B - 2*sqrt(Du*Dv*c*B.^3);
denominator = Du*B + Dv*c + 2*sqrt(Du*Dv*B*c);
a_T = numerator./denominator;

continuous_data = struct();
continuous_data.T = T;
continuous_data.Delta = Delta;
continuous_data.m = m;
continuous_data.turing_level = m.^2 - 4*Du*Dv.*Delta;
continuous_data.a_H = a_H;
continuous_data.a_T = a_T;
end

% ========================================================================
function [fu,fv,gu,gv] = gierer_meinhardt_jacobian_scalar_arrays(A,B,c,gamma)
fu = gamma*c*(B-A)./(A+B);
fv = -gamma*c^2*B.^2./((A+B).^2);
gu = 2*gamma*(A+B)./c;
gv = -gamma*B;
end

% ========================================================================
function [a11,a12,a21,a22,valid] = reaction_amplification_jacobian( ...
    rtype,ht,fu,fv,gu,gv)

valid = true(size(fu));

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

    case 'ASE'
        sg = 1 - ht*gv;
        valid = valid & (abs(sg) > 1e-13);
        sg(~valid) = NaN;

        a11 = 1 + ht*fu + ht^2*fv.*gu./sg;
        a12 = ht*fv./sg;
        a21 = ht*gu./sg;
        a22 = 1./sg;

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

    case 'EVASE'
        a11 = 1 + ht*fu + ht^2*fv.*gu;
        a12 = ht*fv.*(1 + ht*gv);
        a21 = ht*gu;
        a22 = 1 + ht*gv;

    otherwise
        error('Unknown reaction type: %s',rtype);
end

a11(~valid) = NaN;  a12(~valid) = NaN;
a21(~valid) = NaN;  a22(~valid) = NaN;
end

% ========================================================================
% --- TABLE 8 COLOUR CODE -------------------------------------------------
% 0 gray, 1 green (correct), 2 orange (spurious J2 instab.), 3 blue
% (suppressed continuous instab.), 4 white (homogeneous-mode inadmissible,
% excluded from the comparison).
function region = classify_region_map(cont_mask,disc_mask,hom_stable)
% 0 gray   : continuous non-Turing and discrete non-Turing;
% 1 green  : continuous Turing and discrete Turing;
% 2 orange : continuous non-Turing but discrete Turing;
% 3 blue   : continuous Turing but discrete non-Turing;
% 4 white  : homogeneous-mode inadmissible.

if nargin < 3 || isempty(hom_stable)
    hom_stable = true(size(cont_mask));
end

region = zeros(size(cont_mask));
valid = hom_stable;

region(valid &  cont_mask &  disc_mask) = 1;
region(valid & ~cont_mask &  disc_mask) = 2;
region(valid &  cont_mask & ~disc_mask) = 3;
region(~valid) = 4;
end

% ========================================================================
function mask_ds = downsample_mask(mask,stride)
stride = max(1,round(stride));
mask_ds = false(size(mask));
mask_ds(1:stride:end,1:stride:end) = mask(1:stride:end,1:stride:end);
end

% ========================================================================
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

% ========================================================================
function cmap = region_colormap()
% 0 gray, 1 green, 2 orange, 3 blue, 4 white.
cmap = [0.85 0.85 0.85; ...
    0.00 0.70 0.00; ...
    1.00 0.55 0.00; ...
    0.20 0.40 0.85; ...
    1.00 1.00 1.00];
end

% ========================================================================
function add_proxy_legend(tl,last_ax,p,has_cont_boundary,has_disc_boundary, ...
    has_cont_region,has_example_point,example_label)

if ~p.show_boundary_legend || isempty(last_ax) || ~isgraphics(last_ax)
    return;
end

hold(last_ax,'on');

legend_handles = [];
legend_labels = {};

if has_cont_boundary
    h_proxy_cont = plot(last_ax,nan,nan,'k-','LineWidth',1.8);
    legend_handles(end+1) = h_proxy_cont; %#ok<AGROW>
    legend_labels{end+1} = 'continuous Turing boundary'; %#ok<AGROW>
end

if has_disc_boundary
    h_proxy_disc = plot(last_ax,nan,nan,'-','LineWidth',2.0, ...
        'Color',[0.90 0.10 0.10]);
    legend_handles(end+1) = h_proxy_disc; %#ok<AGROW>
    legend_labels{end+1} = 'discrete Turing boundary'; %#ok<AGROW>
end

if has_cont_region
    h_proxy_x = plot(last_ax,nan,nan,'x', ...
        'Color',p.continuous_turing_dot_color, ...
        'LineWidth',0.8,'MarkerSize',6);
    legend_handles(end+1) = h_proxy_x; %#ok<AGROW>
    legend_labels{end+1} = 'continuous Turing region'; %#ok<AGROW>
end

if has_example_point
    h_proxy_pt = plot(last_ax,nan,nan,'ko','MarkerFaceColor','y','MarkerSize',5);
    legend_handles(end+1) = h_proxy_pt; %#ok<AGROW>
    % legend_labels{end+1} = 'example parameters (a0,b0)'; %#ok<AGROW>
    legend_labels{end+1} = ['example parameters ' example_label];
end

if ~isempty(legend_handles)
    % Anchor the legend to the tiled layout so it is centred under the whole
    % grid, and lay the entries out horizontally on a single row.
    if ~isempty(tl) && isgraphics(tl)
        lgd = legend(last_ax,legend_handles,legend_labels, ...
            'Interpreter','none','FontSize',10);
        lgd.Layout.Tile = 'south';   % centred below the whole tiledlayout
    else
        lgd = legend(last_ax,legend_handles,legend_labels, ...
            'Interpreter','none','FontSize',10,'Location','southoutside');
    end
    lgd.Orientation = 'horizontal';  % all entries on a single row
    lgd.NumColumns = numel(legend_handles);
    lgd.Box = 'on';
end

hold(last_ax,'off');
end

% ========================================================================
function save_figure_multiple_formats(fig,basename,output_dir,p)
if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

drawnow;
set(fig,'PaperPositionMode','auto');

% if p.save_pdf
%     pdf_file = fullfile(output_dir,[basename '.pdf']);
%     try
%         exportgraphics(fig,pdf_file,'ContentType','vector','BackgroundColor','white');
%     catch
%         print(fig,pdf_file,'-dpdf','-painters','-bestfit');
%     end
%     fprintf('Saved PDF: %s\n',pdf_file);
% end

if p.save_png
    png_file = fullfile(output_dir,[basename '.png']);
    try
        exportgraphics(fig,png_file,'Resolution',300,'BackgroundColor','white');
    catch
        print(fig,png_file,'-dpng','-r300');
    end
    fprintf('Saved PNG: %s\n',png_file);
end

if p.save_fig
    fig_file = fullfile(output_dir,[basename '.fig']);
    try
        savefig(fig,fig_file);
        fprintf('Saved FIG: %s\n',fig_file);
    catch
    end
end

% Flush the graphics event queue so the figure windows become interactive
% again after exportgraphics/print, which can otherwise leave them frozen.
figure(fig);
drawnow;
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
