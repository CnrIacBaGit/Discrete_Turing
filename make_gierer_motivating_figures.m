% make_gierer_motivating_figures.m
%
% Publication-oriented figures for the revised Gierer--Meinhardt paper.
%
% The script produces figures for two motivating examples:
%
% EXAMPLE 1. Stable spurious IMEX pattern.
%   Continuous model is Turing stable: h(mu)>0 for all mu>=0.
%   IE-EE/IMEX creates a stable non-homogeneous numerical pattern.
%   SE/PE-type schemes remain stable and suppress the perturbation.
%
% EXAMPLE 2. Spurious stability of IE-ASE / IMSP.
%   Continuous model is genuinely Turing unstable: h(mu)<0 on a modal band.
%   IE-EE/IMEX detects the Turing pattern.
%   IE-ASE/APE and EX-ASE/APE are spuriously stable and suppress it.
%
% Notation:
%   IE-EE  = IMEX
%   IE-ASE = IMSP in the current draft
%
% -------------------------------------------------------------------------

clear; close all; clc;
tic
FS = 12;
FW = 'bold';

outdir = 'Figures_gm';
if ~exist(outdir,'dir')
    mkdir(outdir);
end

runExample1 = true;
runExample2 = true;

%% ------------------------------------------------------------------------
%  Global method list for the linear Jury scan
% -------------------------------------------------------------------------
allMethods = { ...
    'IE-EE', ...
    'IE-SE', 'IE-PE', ...
    'IE-ASE', 'IE-APE', ...
    'IE-EVSE', 'IE-EVPE', ...
    'IE-EVASE', 'IE-EVAPE', ...
    'EX-EE', ...
    'EX-SE', 'EX-PE', ...
    'EX-ASE', 'EX-APE', ...
    'EX-EVSE', 'EX-EVPE', ...
    'EX-EVASE', 'EX-EVAPE'};

%% ------------------------------------------------------------------------
%  Example 1: stable spurious IMEX pattern
% -------------------------------------------------------------------------
if runExample1
    cfg = struct();

    cfg.tag = 'ex1_imex_spurious';
    cfg.title = 'Example 1: stable spurious IMEX pattern';

    % Time-rescaled version of the stable spurious IMEX example, with h_t < 1.
    cfg.Du = 1;
    cfg.Dv = 12;

    cfg.a = 2;
    cfg.b = 0.15;
    cfg.c = 0.4;
    cfg.gamma = 10;

    cfg.Lx = 20;
    cfg.Ly = 20;
    cfg.nx = 200;
    cfg.ny = cfg.nx;

    cfg.ht = 0.67;
    cfg.tf = 800.0;   % enough for visible saturation; increase to 250 if desired

    cfg.eps0 = 1e-3;
    cfg.rngSeed = 2;

    % Low mode in the spurious IMEX unstable band.
    cfg.phiFun = @(xx,yy,Lx,Ly) cos(2*pi*xx/Lx);

    cfg.methodsToRun = {'IE-EE','IE-SE','EX-EE','EX-SE'};
    cfg.panelMethods = {'IE-EE','IE-SE','EX-EE','EX-SE'};
    cfg.rhoMethods   = {'IE-EE','IE-SE','EX-EE','EX-SE'};

    cfg.muMax = 5;
    cfg.nMu = 40001;

    cfg.plotDeviation = true;   % plot u-u_e
    cfg.patternFigureTitle = 'Stable spurious numerical pattern: IMEX vs SE/PE';
    cfg.meanUFigureTitle = 'Example 1: evolution of the spatial mean of U';
    cfg.incrementFigureTitle = 'Example 1: convergence measured by ||U^{k+1}-U^k||_2';
    cfg.rhoFigureTitle = 'Example 1: modal spectral radius';

    run_gierer_case(cfg, allMethods, outdir);
end

%% ------------------------------------------------------------------------
%  Example 2: spurious stability of IE-ASE / IMSP
% -------------------------------------------------------------------------
if runExample2
    cfg = struct();

    cfg.tag = 'ex2_iease_spurious_stability';
    cfg.title = 'Example 2: spurious stability of IE-ASE / IMSP';

    % This parameter set is inside the continuous Turing regime.
    cfg.Du = 1;
    cfg.Dv = 160;

    cfg.a = 0.6933;
    cfg.b = 2.0;
    cfg.c = 1.0;
    cfg.gamma = 5;

    cfg.Lx = 20.0;
    cfg.Ly = 20.0;
    cfg.nx = 200;
    cfg.ny = cfg.nx;

    cfg.ht = 0.05;
    cfg.tf = 400.0;

    cfg.eps0 = 1e-3;
    cfg.rngSeed = 2;

    % Seed a mode inside the continuous Turing band.
    cfg.kseed = 3;
    cfg.phiFun = @(xx,yy,Lx,Ly) cos(3*pi*xx/Lx);

    cfg.methodsToRun = {'IE-EE','IE-ASE','EX-EE','EX-ASE'};
    cfg.panelMethods = {'IE-EE','IE-ASE','EX-EE','EX-ASE'};
    cfg.rhoMethods   = {'IE-EE','IE-ASE','EX-EE','EX-ASE'};

    cfg.muMax = 5;
    cfg.nMu = 40001;

    cfg.plotDeviation = false;  % plot u itself; patterns/suppression clearer
    cfg.patternFigureTitle = 'Continuous Turing pattern detected by IMEX, suppressed by IE-ASE/APE';
    cfg.meanUFigureTitle = 'Example 2: evolution of the spatial mean of U';
    cfg.incrementFigureTitle = 'Example 2: convergence measured by ||U^{k+1}-U^k||_2';    cfg.rhoFigureTitle = 'Example 2: modal spectral radius';

    run_gierer_case(cfg, allMethods, outdir);
end

toc

%% =========================================================================
%  Main case runner
% =========================================================================
function run_gierer_case(cfg, allMethods, outdir)

    fprintf('\n============================================================\n');
    fprintf('%s\n', cfg.title);
    fprintf('============================================================\n');

    Du = cfg.Du; Dv = cfg.Dv;
    a = cfg.a; b = cfg.b; c = cfg.c; gamma = cfg.gamma;
    Lx = cfg.Lx; Ly = cfg.Ly;
    nx = cfg.nx; ny = cfg.ny;
    ht = cfg.ht; tf = cfg.tf;

    ue = (a+b)/c;
    ve = (a+b)^2/(c^2*b);

    fprintf('Parameters: Du=%.10g, Dv=%.10g, a=%.10g, b=%.10g, c=%.10g, gamma=%.10g\n', ...
        Du,Dv,a,b,c,gamma);
    fprintf('Domain: [0,%.4g] x [0,%.4g], nx=ny=%d, ht=%.10g, tf=%.10g\n', ...
        Lx,Ly,nx,ht,tf);
    fprintf('Equilibrium: ue = %.10f, ve = %.10f\n', ue, ve);

    % Continuous diagnostics.
    cont = continuous_diagnostics(Du,Dv,a,b,c,gamma);
    fprintf('Continuous diagnostics: trace = %.10f, det = %.10f, s = %.10f, min h = %.10f\n', ...
        cont.trJ, cont.detJ, cont.sTur, cont.hmin);

    if cont.trJ < 0 && cont.detJ > 0 && cont.hmin > 0
        fprintf('Continuous model: kinetically stable and Turing stable.\n');
    elseif cont.trJ < 0 && cont.detJ > 0 && cont.hmin < 0
        fprintf('Continuous model: kinetically stable and Turing unstable, band mu in (%.6f, %.6f).\n', ...
            cont.z1, cont.z2);
    else
        fprintf('WARNING: continuous diagnostics do not give the expected regime.\n');
    end

    % Spatial grid.
    hx = Lx/(nx-1);
    hy = Ly/(ny-1);
    x = linspace(0,Lx,nx);
    y = linspace(0,Ly,ny);
    [xx,yy] = meshgrid(x,y);

    % Initial perturbation.
    rng(cfg.rngSeed);
    phi = cfg.phiFun(xx,yy,Lx,Ly);
    U0 = ue + cfg.eps0*(phi + 0.05*randn(ny,nx));
    V0 = ve + cfg.eps0*(0.05*phi + 0.05*randn(ny,nx));

    % Linear modal scan.
    muGrid = linspace(0,cfg.muMax,cfg.nMu);
    diagTable = linear_scan_all_methods(allMethods, muGrid, ht, Du, Dv, a, b, c, gamma);
    disp(diagTable);

    writetable(diagTable, fullfile(outdir, [cfg.tag '_linear_scan.csv']));

    % Time simulations.
    nt = floor(tf/ht) + 1;
    t = (0:nt-1)*ht;

    nMethods = numel(cfg.methodsToRun);
    finalU  = cell(nMethods,1);
    finalV  = cell(nMethods,1);
    finalMeanU = cell(nMethods,1);
    finalIncrement = cell(nMethods,1);
    results = struct([]);

    for im = 1:nMethods
        methodName = cfg.methodsToRun{im};
        fprintf('\nRunning %s ...\n', methodName);

        try
            [U,V,meanU,increment,stopInfo] = simulate_one_method(methodName, U0, V0, ...
    nx,hx,ht, nt, Du, Dv, a, b, c, gamma, ue);
            finalU{im} = U;
            finalV{im} = V;
            finalMeanU{im} = meanU;
            finalIncrement{im} = increment;

            results(im).method = string(methodName);
            results(im).ok = true;
            results(im).message = stopInfo.reason;
            results(im).initialMeanU = meanU(1);
            results(im).finalMeanU   = meanU(end);

            results(im).initialIncrement = increment(2);
            results(im).finalIncrement   = increment(end);
            results(im).maxAbsDeviation = max(abs(U(:)-ue));
            results(im).minU = min(U(:));
            results(im).maxU = max(U(:));
            results(im).minV = min(V(:));
            results(im).maxV = max(V(:));
            results(im).stopTime = stopInfo.time;

            fprintf('%s done. Stop info: %s\n', ...
                methodName, stopInfo.reason);

        catch ME
            finalU{im} = [];
            finalV{im} = [];
            finalMeanU{im} = [];
            finalIncrement{im} = [];

            results(im).method = string(methodName);
            results(im).ok = false;
            results(im).message = string(ME.message);
            results(im).initialMeanU = NaN;
            results(im).finalMeanU = NaN;
            results(im).initialIncrement = NaN;
            results(im).finalIncrement = NaN;
            results(im).maxAbsDeviation = NaN;
            results(im).minU = NaN;
            results(im).maxU = NaN;
            results(im).minV = NaN;
            results(im).maxV = NaN;
            results(im).stopTime = NaN;

            fprintf('%s failed: %s\n', methodName, ME.message);
        end
    end

    resultsTable = struct2table(results);
    disp(resultsTable);
    writetable(resultsTable, fullfile(outdir, [cfg.tag '_time_results.csv']));

    % Figures.
    make_pattern_panels(cfg, outdir, x, y, xx, yy, finalU, ue);
    make_meanU_figure(cfg,outdir,t,finalMeanU);
    make_increment_figure(cfg,outdir,t,finalIncrement);
end

%% =========================================================================
%  Figures
% =========================================================================
function make_pattern_panels(cfg, outdir, x, y, xx, yy, finalU, ue)

    nPanels = numel(cfg.panelMethods);
    nCols = 2;
    nRows = ceil(nPanels/nCols);

    % Common symmetric color range for u-u_e, or common range for u.
    values = [];
    idxRef = find(strcmp(cfg.methodsToRun,'IE-EE'),1);
    Zref = finalU{idxRef};
    climRef = [min(Zref(:)), max(Zref(:))];
    fig = figure('Name',[cfg.tag ' patterns'],'Color','w','Position',[100 100 900 720]);
    tiledlayout(nRows,nCols,'Padding','compact','TileSpacing','compact');

    for ip = 1:nPanels
        methodName = cfg.panelMethods{ip};
        idx = find(strcmp(cfg.methodsToRun,methodName),1);

        nexttile
        if ~isempty(idx) && ~isempty(finalU{idx})
            Z = finalU{idx};
            pcolor(xx,yy,Z)
            shading interp
            axis equal tight
            caxis(climRef)
            colorbar
            cb = colorbar;
            cb.FontSize = 12;
            cb.FontWeight = 'bold';
            xlabel('x','FontSize',12,'FontWeight','bold')
            ylabel('y','FontSize',12,'FontWeight','bold')
            title(method_label(methodName), ...
                'Interpreter','none', ...
                'FontSize',12, ...
                'FontWeight','bold')
        else
            axis off
            title([method_label(methodName) ' failed/not run'],'Interpreter','none')
        end
    end

    sgtitle(cfg.patternFigureTitle, ...
    'Interpreter','none', ...
    'FontSize',14, ...
    'FontWeight','bold');

    save_figure(fig, outdir, [cfg.tag '_patterns']);
end

function save_figure(fig, outdir, basename)
    pngFile = fullfile(outdir, [basename '.png']);
    figFile = fullfile(outdir, [basename '.fig']);

    set(fig,'PaperPositionMode','auto');
    set(findall(fig,'Type','Axes'), ...
        'FontSize',12, ...
        'FontWeight','bold');

    set(findall(fig,'Type','Legend'), ...
        'FontSize',10);
    try
        exportgraphics(fig,pngFile,'Resolution',300);
    catch
        print(fig,pngFile,'-dpng','-r300');
    end
    savefig(fig,figFile);
end

%% =========================================================================
%  Simulation
% =========================================================================
function [U,V,meanU,increment,stopInfo] = simulate_one_method(methodName, U0, V0, ...
    nx,hx,ht, nt, Du, Dv, a, b, c, gamma, ue)

    [diffType,reactionType] = parse_method(methodName);
    T = ECDF(nx, hx);
    I = eye(nx);
    U = U0;
    V = V0;

    meanU = NaN*zeros(1,nt);
    increment = zeros(1,nt);

    meanU(1) = mean(U(:));
    increment(1) = NaN;

    switch diffType
        case 'IE'
            A1 = I-Du*ht*T;
            B = -ht*T';
            A2 = I-Dv*ht*T;
            [Qa1,Ra1] = eig(A1);  %A=Qa*Ra*inv(Qa)
            [Qa2,Ra2] = eig(A2);  %A=Qa*Ra*inv(Qa)
            [Qb,Rb] = eig(B);  %B=Qb*Rb*inv(Qb)
            I_Qa1 = inv(Qa1);
            I_Qa2 = inv(Qa2);
            I_Qb = inv(Qb);
            dA1 = diag(Ra1);
            dA2 = diag(Ra2);
            dB = diag(Rb);
            Inveig_u = 1./(dA1*ones(1,nx) + ones(nx,1)*dB');
            Inveig_v = 1./(dA2*ones(1,nx) + ones(nx,1)*Dv*dB');
        case 'EX'
            % EX-EE splitting (Lie): first explicit-Euler reaction (U1 = U + ht*F),
            % then EXACT diffusion  U_{n+1} = exp(ht*T11) * U1 * exp(ht*T12).
            % With T11 = Du*Tx (acts from the LEFT) and T12 = Du*Ty (acts from the
            % RIGHT, entering transposed), the right factor must be diagonalized
            % through the eigenvectors of T' -- exactly as in the IE branch, which
            % uses Qa1 (eig of A1, i.e. of T) on the left and Qb (eig of T') on the
            % right. Using QT on both sides would be correct only for symmetric T;
            % the ECDF Neumann correction is NOT symmetric, hence T and T' have
            % different eigenvectors.
            [QT,ET]   = eig(T);      % left-side basis  (eigenvectors of T)
            [QTt,ETt] = eig(T.');    % right-side basis (eigenvectors of T')
            IQT  = inv(QT);
            IQTt = inv(QTt);
            lam  = diag(ET);         % eigenvalues of T   (should be <= 0)
            lamt = diag(ETt);        % eigenvalues of T'  (same set as lam)
            % Modal exponential factors: exp(ht*Du*lam_i) on the left index,
            % exp(ht*Du*lamt_j) on the right index. Outer product over (i,j).
            ExpEigU = (exp(ht*Du*lam)) * (exp(ht*Du*lamt)).';
            ExpEigV = (exp(ht*Dv*lam)) * (exp(ht*Dv*lamt)).';
        otherwise
            error('Unknown diffusion type %s.', diffType);
    end

    Ulast = U;
    Vlast = V;
    lastValidStep = 1;

    stopInfo = struct('stopped',false,'step',nt,'time',(nt-1)*ht,'reason',"completed");

    for k = 1:nt-1
        try
            [U1,V1] = reaction_step(U,V,reactionType,ht,a,b,c,gamma);
        catch ME
            U = Ulast;
            V = Vlast;
            stopInfo.stopped = true;
            stopInfo.step = k;
            stopInfo.time = (k-1)*ht;
            stopInfo.reason = "reaction step stopped: " + string(ME.message);
            return
        end
        switch diffType
            case 'IE'
                Cc_u = I_Qa1*U1*Qb;
                Cc_v = I_Qa2*V1*Qb;
                Xx = Cc_u.*Inveig_u;
                Yy = Cc_v.*Inveig_v;
                Unew = Qa1*Xx*I_Qb;
                Vnew = Qa2*Yy*I_Qb;
            case 'EX'
                % EX-EE: diffusion exact step applied to the post-reaction U1,V1.
                %   U_{n+1} = exp(ht*T11) * U1 * exp(ht*T12)
                % Left transform uses eig(T) (QT,IQT); right transform uses
                % eig(T') (QTt,IQTt). Modal damping by ExpEigU/ExpEigV.
                Cc_u = IQT * U1 * QTt;
                Cc_v = IQT * V1 * QTt;
                Uhat = Cc_u .* ExpEigU;
                Vhat = Cc_v .* ExpEigV;
                Unew = QT * Uhat * IQTt;
                Vnew = QT * Vhat * IQTt;
        end
  

        if min(Unew(:)) <= 0 || min(Vnew(:)) <= 0 || ...
                any(~isfinite(Unew(:))) || any(~isfinite(Vnew(:)))
            U = Ulast;
            V = Vlast;
            stopInfo.stopped = true;
            stopInfo.step = k;
            stopInfo.time = (k-1)*ht;
            stopInfo.reason = "loss of positivity or finite values";
            return
        end

        U = Unew;
        V = Vnew;
        meanU(k+1) = mean(U(:));
        increment(k+1) = norm(U(:)-Ulast(:),2);

        Ulast = U;
        Vlast = V;
        lastValidStep = k+1;

    end
end

function [U1,V1] = reaction_step(U,V,reactionType,ht,a,b,c,gamma)

    switch reactionType

        case 'EE'
            U1 = U + ht*gamma*(a + U.^2./V - c.*U);
            V1 = V + ht*gamma*(U.^2 - b.*V);

        case 'SE'
            U1 = se_u_step(U,V,ht,a,c,gamma);
            V1 = V + ht*gamma*(U1.^2 - b.*V);

        case 'ASE'
            V1 = (V + ht*gamma*(U.^2)) ./ (1 + ht*gamma*b);
            U1 = U + ht*gamma*(a + U.^2./V1 - c.*U);

        case 'EVSE'
            U1 = U + ht*gamma*(a + U.^2./V - c.*U);
            V1 = V + ht*gamma*(U1.^2 - b.*V);

        case 'EVASE'
            V1 = V + ht*gamma*(U.^2 - b.*V);
            U1 = U + ht*gamma*(a + U.^2./V1 - c.*U);

        case 'PE'
            U1 = pe_u_step(U,V,ht,a,c,gamma);
            V1 = V .* exp(ht*gamma*(U1.^2 - b.*V)./V);

        case 'APE'
            V1 = ape_v_step(U,V,ht,b,gamma);
            U1 = U .* exp(ht*gamma*(a + U.^2./V1 - c.*U)./U);

        case 'EVPE'
            U1 = U .* exp(ht*gamma*(a + U.^2./V - c.*U)./U);
            V1 = V .* exp(ht*gamma*(U1.^2 - b.*V)./V);

        case 'EVAPE'
            V1 = V .* exp(ht*gamma*(U.^2 - b.*V)./V);
            U1 = U .* exp(ht*gamma*(a + U.^2./V1 - c.*U)./U);

        otherwise
            error('Unknown reaction type %s.',reactionType);
    end

    if min(U1(:)) <= 0 || min(V1(:)) <= 0 || ...
            any(~isfinite(U1(:))) || any(~isfinite(V1(:)))
        error('reaction step produced non-positive or non-finite values');
    end
end

%% =========================================================================
%  Reaction substeps
% =========================================================================
function U1 = se_u_step(U,V,ht,a,c,gamma)

    Acoef = ht*gamma ./ V;
    Bcoef = -(1 + ht*gamma*c);
    Ccoef = U + ht*gamma*a;

    disc = Bcoef.^2 - 4*Acoef.*Ccoef;

    if min(disc(:)) < 0
        error('negative discriminant in SE step');
    end

    root1 = (-Bcoef - sqrt(disc)) ./ (2*Acoef);
    root2 = (-Bcoef + sqrt(disc)) ./ (2*Acoef);

    useRoot1 = abs(root1-U) <= abs(root2-U);
    U1 = root1;
    U1(~useRoot1) = root2(~useRoot1);
end

function U1 = pe_u_step(U,V,ht,a,c,gamma)

    U1 = max(U,realmin);
    maxIter = 35;
    tol = 1e-11;

    for it = 1:maxIter
        R  = log(U1./U) - ht*gamma*(a + U1.^2./V - c.*U1)./U;
        dR = 1./U1 - ht*gamma*(2.*U1./V - c)./U;

        step = R ./ dR;
        Unew = U1 - step;

        bad = Unew <= 0 | ~isfinite(Unew);
        Unew(bad) = 0.5*U1(bad);

        err = max(abs(step(:))./max(1,abs(U1(:))));
        U1 = Unew;

        if err < tol
            return
        end
    end
end

function V1 = ape_v_step(U,V,ht,b,gamma)

    V1 = (V + ht*gamma*(U.^2)) ./ (1 + ht*gamma*b);
    V1 = max(V1,realmin);

    maxIter = 35;
    tol = 1e-11;

    for it = 1:maxIter
        R  = log(V1./V) - ht*gamma*(U.^2 - b.*V1)./V1;
        dR = 1./V1 + ht*gamma*(U.^2)./(V1.^2);

        step = R ./ dR;
        Vnew = V1 - step;

        bad = Vnew <= 0 | ~isfinite(Vnew);
        Vnew(bad) = 0.5*V1(bad);

        err = max(abs(step(:))./max(1,abs(V1(:))));
        V1 = Vnew;

        if err < tol
            return
        end
    end
end

%% =========================================================================
%  Linear diagnostics
% =========================================================================
function diagTable = linear_scan_all_methods(methods,muGrid,ht,Du,Dv,a,b,c,gamma)

    nM = numel(methods);

    methodCol = strings(nM,1);
    rho0Col = zeros(nM,1);
    maxRhoCol = zeros(nM,1);
    muAtMaxCol = zeros(nM,1);
    minJ1Col = zeros(nM,1);
    minJ2Col = zeros(nM,1);
    minJ3Col = zeros(nM,1);
    statusCol = strings(nM,1);

    for im = 1:nM
        methodName = methods{im};
        [diffType,reactionType] = parse_method(methodName);

        A = reaction_jacobian(reactionType,ht,a,b,c,gamma);
        [rho,J1,J2,J3] = modal_diagnostics(diffType,A,muGrid,ht,Du,Dv);

        [maxRho,idxMax] = max(rho);

        methodCol(im) = string(methodName);
        rho0Col(im) = rho(1);
        maxRhoCol(im) = maxRho;
        muAtMaxCol(im) = muGrid(idxMax);
        minJ1Col(im) = min(J1);
        minJ2Col(im) = min(J2);
        minJ3Col(im) = min(J3);

        if rho(1) >= 1
            statusCol(im) = "unstable homogeneous";
        elseif maxRho > 1
            statusCol(im) = "spurious spatial";
        else
            statusCol(im) = "stable";
        end
    end

    diagTable = table(methodCol,rho0Col,maxRhoCol,muAtMaxCol, ...
        minJ1Col,minJ2Col,minJ3Col,statusCol, ...
        'VariableNames', {'method','rho0','maxRho','muAtMaxRho', ...
        'minJ1','minJ2','minJ3','status'});
end

function A = reaction_jacobian(reactionType,ht,a,b,c,gamma)

    fu = gamma*c*(b-a)/(a+b);
    fv = -gamma*c^2*b^2/(a+b)^2;
    gu = 2*gamma*(a+b)/c;
    gv = -gamma*b;

    switch reactionType

        case 'EE'
            A = [1+ht*fu, ht*fv; ...
                 ht*gu,   1+ht*gv];

        case {'ASE','APE'}
            sg = 1 - ht*gv;
            A = [1 + ht*fu + ht^2*fv*gu/sg, ht*fv/sg; ...
                 ht*gu/sg,                    1/sg];

        case {'SE','PE'}
            sf = 1 - ht*fu;
            A = [1/sf,                         ht*fv/sf; ...
                 ht*gu/sf, 1 + ht*gv + ht^2*gu*fv/sf];

        case {'EVSE','EVPE'}
            A = [1 + ht*fu,              ht*fv; ...
                 ht*gu*(1 + ht*fu), 1 + ht*gv + ht^2*gu*fv];

        case {'EVASE','EVAPE'}
            A = [1 + ht*fu + ht^2*fv*gu, ht*fv*(1 + ht*gv); ...
                 ht*gu,                  1 + ht*gv];

        otherwise
            error('Unknown reaction type %s.',reactionType);
    end
end

function [rho,J1,J2,J3] = modal_diagnostics(diffType,A,mu,ht,Du,Dv)

    switch diffType
        case 'IE'
            bu = 1 ./ (1 + ht*Du*mu);
            bv = 1 ./ (1 + ht*Dv*mu);
        case 'EX'
            bu = exp(-ht*Du*mu);
            bv = exp(-ht*Dv*mu);
        otherwise
            error('Unknown diffusion type %s.',diffType);
    end

    a11 = A(1,1); a12 = A(1,2);
    a21 = A(2,1); a22 = A(2,2);

    G11 = bu*a11;
    G12 = bu*a12;
    G21 = bv*a21;
    G22 = bv*a22;

    tau = G11 + G22;
    detG = G11.*G22 - G12.*G21;

    disc = tau.^2 - 4*detG;

    rho = zeros(size(mu));
    realMask = disc >= 0;

    sqrtDisc = sqrt(max(disc,0));
    lam1 = (tau + sqrtDisc)/2;
    lam2 = (tau - sqrtDisc)/2;

    rho(realMask) = max(abs(lam1(realMask)),abs(lam2(realMask)));
    rho(~realMask) = sqrt(max(detG(~realMask),0));

    J1 = 1 - tau + detG;
    J2 = 1 + tau + detG;
    J3 = 1 - detG;
end



function cont = continuous_diagnostics(Du,Dv,a,b,c,gamma)

    fu = gamma*c*(b-a)/(a+b);
    fv = -gamma*c^2*b^2/(a+b)^2;
    gu = 2*gamma*(a+b)/c;
    gv = -gamma*b;

    trJ = fu + gv;
    detJ = fu*gv - fv*gu;
    sTur = Du*gv + Dv*fu;

    if sTur <= 0
        hmin = detJ;
        z1 = NaN;
        z2 = NaN;
    else
        hmin = detJ - sTur^2/(4*Du*Dv);
        disc = sTur^2 - 4*Du*Dv*detJ;
        if disc > 0
            z1 = (sTur - sqrt(disc))/(2*Du*Dv);
            z2 = (sTur + sqrt(disc))/(2*Du*Dv);
        else
            z1 = NaN;
            z2 = NaN;
        end
    end

    cont = struct('fu',fu,'fv',fv,'gu',gu,'gv',gv, ...
        'trJ',trJ,'detJ',detJ,'sTur',sTur,'hmin',hmin,'z1',z1,'z2',z2);
end

function [diffType,reactionType] = parse_method(methodName)

    methodName = char(methodName);

    if strcmp(methodName,'IMEX')
        methodName = 'IE-EE';
    elseif strcmp(methodName,'IMSP')
        methodName = 'IE-ASE';
    end

    parts = split(string(methodName),'-');
    if numel(parts) ~= 2
        error('Method name must have the form IE-SE, EX-ASE, etc.');
    end

    diffType = char(parts(1));
    reactionType = char(parts(2));
end

function label = method_label(methodName)
    switch char(methodName)
        case 'IE-EE'
            label = 'IE-EE (IMEX)';
        case 'IE-ASE'
            label = 'IE-ASE (IMSP)';
        otherwise
            label = char(methodName);
    end
end

function make_meanU_figure(cfg,outdir,t,finalMeanU)

fig = figure('Color','w',...
    'Position',[120 120 850 520]);

hold on

for im = 1:numel(cfg.methodsToRun)

    if ~isempty(finalMeanU{im})

        nk = numel(finalMeanU{im});

        plot(t(1:nk),finalMeanU{im}, ...
            'LineWidth',1.8,...
            'DisplayName',method_label(cfg.methodsToRun{im}));
    end
end

xlabel('t','FontSize',12,'FontWeight','bold')

ylabel('mean(U)', ...
    'FontSize',12, ...
    'FontWeight','bold')

title('Spatial mean of U', ...
    'FontSize',12, ...
    'FontWeight','bold')
lgd = legend('Location','best');
lgd.FontSize = 10;
lgd.FontWeight = 'bold';
grid on

save_figure(fig,outdir,[cfg.tag '_meanU']);
end

function make_increment_figure(cfg,outdir,t,finalIncrement)

fig = figure('Color','w',...
    'Position',[120 120 850 520]);

hold on

for im = 1:numel(cfg.methodsToRun)

    if ~isempty(finalIncrement{im})

        nk = numel(finalIncrement{im});

        semilogy(t(2:nk),finalIncrement{im}(2:end), ...
            'LineWidth',1.8,...
            'DisplayName',method_label(cfg.methodsToRun{im}));
    end
end

xlabel('t','FontSize',12,'FontWeight','bold')

ylabel('||U^{k+1}-U^k||_2', ...
    'FontSize',12, ...
    'FontWeight','bold')

title('Step-to-step increment', ...
    'FontSize',12, ...
    'FontWeight','bold')
lgd = legend('Location','best');
lgd.FontSize = 10;
lgd.FontWeight = 'bold';
grid on

save_figure(fig,outdir,[cfg.tag '_increment']);
end


function  M = ECDF(dim,h)
n=dim;
e=ones(n,1);

A = spdiags([e, -2*e, e], 0:2, n, n+2);
v0 = -(2/3)*[2, -1/2, zeros(1,n-2)];
vf = (2/3)*[ zeros(1,n-2), 1/2 -2];

A = full(A);
A = h^(-2)*(A);
M = A(:,2:n+1);
bcNeu = -(kron(A(:,1),v0)+ kron(A(:,end),vf));
M = M + bcNeu;
end