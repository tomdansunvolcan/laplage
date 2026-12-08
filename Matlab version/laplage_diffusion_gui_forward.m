function laplage_diffusion_gui_forward
%LAPLAGE_DIFFUSION_GUI_FORWARD  Forward Mg-in-plagioclase diffusion (no fitting).
%
%   Pure forward-modeling tool: no Mg data is loaded or compared. Inputs are An
%   and x only, from either
%     - a profile folder containing An.mat + x.mat, or
%     - a multi-profile spreadsheet in the cleaned 5-column format
%       (spot | profile | Mg | x um | An mol%; the Mg column is ignored),
%       e.g. the synthetic test library, navigated with < Prev / Next >.
%   The user supplies the melt Mg in equilibrium with the rim (final state) and
%   the initial interior melt Mg directly; initial/final Mg-in-plagioclase
%   follow from the chosen partitioning model, and the diffusion model is
%   integrated forward to three user-entered timescales (default 1/10/100 yr).
%
%   Uses compute_partitioning.m (for RTlnK only) and diffusion_forward.m.
%   Run with: laplage_diffusion_gui_forward

R = 8.3144621;
col = struct('dark','#001219','navy','#005F73','sea','#219EBC', ...
             'lightsea','#94D2BD','sun','#FFB703','lightred','#ff7366','red','#AE2012');
tcol = {'#FFB703','#FF6700','#9B2226'};   % snapshot colours: early -> late
APP_NAME = laplage_appname();          % single source of truth; see laplage_appname.m
[DMODEL_KEYS, DMODEL_ITEMS, DMODEL_TIP] = mg_diffusivity_models();   % D_Mg dropdown contents

D = struct('loaded',false,'An',[],'An_raw',[],'x',[],'folder','', ...
           'profiles',[],'np',0,'cur',1,'customMg',[],'customMgLoaded',false);
H = struct();
Last = struct('has',false,'Mg',[],'days',0);   % longest-time snapshot from the last run

% ===================== build window =======================================
fig = uifigure('Name',[APP_NAME ' -- Forward model'],'Position',[80 60 1240 890]);
% Arial everywhere (incl. exported PDFs): set BEFORE children are created
set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial', ...
        'DefaultLegendFontName','Arial','DefaultConstantlineFontName','Arial');
G = uigridlayout(fig,[2 2]);  G.ColumnWidth = {310,'1x'};  G.RowHeight = {30,'1x'};

% ---- top: app name banner (edit laplage_appname.m to rename/re-version) ----
H.appName = uilabel(G,'Text',APP_NAME,'FontWeight','bold','FontSize',16,'FontColor',col.dark);
H.appName.Layout.Row = 1;  H.appName.Layout.Column = [1 2];

cp = uipanel(G,'Title','Controls','FontWeight','bold');  cp.Layout.Column = 1;  cp.Layout.Row = 2;
cg = uigridlayout(cp,[29 2]);
cg.RowHeight = {26,26,26,18, 24,24,24,24,24, 24,24, 34,24, 24,24, 24,18,20, 20,20,24, 24,24,24, 26,26,26,56,96};   % status, result: fixed (a '1x' row collapses to 0 once the grid scrolls)
cg.ColumnWidth = {135,'1x'};  cg.RowSpacing = 3;
cg.Scrollable = 'on';                  % keeps every control reachable on short screens

H.loadBtn = uibutton(cg,'Text','Load profile folder...','ButtonPushedFcn',@onLoadFolder);
H.loadBtn.Layout.Row = 1;  H.loadBtn.Layout.Column = [1 2];
H.loadXlsBtn = uibutton(cg,'Text','Load test dataset (.xlsx)...','ButtonPushedFcn',@onLoadSheet);
H.loadXlsBtn.Layout.Row = 2;  H.loadXlsBtn.Layout.Column = [1 2];

H.prevNav = uibutton(cg,'Text','< Prev','ButtonPushedFcn',@onPrev);
H.prevNav.Layout.Row = 3;  H.prevNav.Layout.Column = 1;
H.nextNav = uibutton(cg,'Text','Next >','ButtonPushedFcn',@onNext);
H.nextNav.Layout.Row = 3;  H.nextNav.Layout.Column = 2;

H.profLbl = uilabel(cg,'Text','(no profile loaded)','FontAngle','italic');
H.profLbl.Layout.Row = 4;  H.profLbl.Layout.Column = [1 2];

addLabel(cg,5,1,'Partition model');
H.model = uidropdown(cg,'Items',{'Bindeman 1998','Mutch 2022','Custom','Dohmen & Blundy 2014'}, ...
    'ItemsData',[1 2 3 4],'Value',1,'ValueChangedFcn',@onParam);
H.model.Layout.Row = 5;  H.model.Layout.Column = 2;

H.Acustom = addNum(cg,6,'Custom A',-34100,@onParam);
H.Bcustom = addNum(cg,7,'Custom B',-17400,@onParam);
H.SiO2    = addNum(cg,8,'SiO2 melt (wt%)',60,@onParam);
H.Tmean   = addNum(cg,9,'T (C)',1000,@onParam);

% Mg diffusivity model (see mg_diffusivity.m). aSiO2 is only used by Faak and
% Audetat; Van Orman et al. (2014) experiments were buffered near aSiO2 = 1.
addLabel(cg,10,1,'D_Mg model');
H.Dmodel = uidropdown(cg,'Items',DMODEL_ITEMS,'ItemsData',DMODEL_KEYS, ...
    'Value','vanorman2014','ValueChangedFcn',@onParam,'Tooltip',DMODEL_TIP);
H.Dmodel.Layout.Row = 10;  H.Dmodel.Layout.Column = 2;
H.aSiO2   = addNum(cg,11,'aSiO2 (for D_Mg)',1,@onParam);
H.aSiO2.Limits = [0.01 1];
H.aSiO2.Tooltip = 'Silica activity relative to quartz (1 = quartz-saturated). Used by the Faak and Audetat diffusivity models only.';

addLabel(cg,12,1,'rim_pos (nodes)');
H.rim = uislider(cg,'Limits',[1 10],'Value',1,'MajorTicks',[1 10],'MajorTickLabels',{'1','10'}, ...
    'ValueChangedFcn',@onRim,'Tag','rim');
H.rim.Layout.Row = 12;  H.rim.Layout.Column = 2;
H.rimLbl = uilabel(cg,'Text','rim_pos = 1','FontWeight','bold','Tag','rimLbl');
H.rimLbl.Layout.Row = 13;  H.rimLbl.Layout.Column = 1;
H.rimEdit = uieditfield(cg,'numeric','Value',1,'Limits',[1 10],'RoundFractionalValues','on', ...
    'ValueChangedFcn',@onRimEdit,'Tag','rimEdit');
H.rimEdit.Layout.Row = 13;  H.rimEdit.Layout.Column = 2;

H.MgRim = addNum(cg,14,'Rim melt Mg (wt%)',1.0,@onParam);       % final melt (eq. with rim)
H.MgInt = addNum(cg,15,'Interior melt Mg (wt%)',2.0,@onParam);  % initial interior melt

H.loadInitBtn = uibutton(cg,'Text','Load initial Mg profile...','ButtonPushedFcn',@onLoadInitProfile);
H.loadInitBtn.Layout.Row = 16;  H.loadInitBtn.Layout.Column = [1 2];
H.customLbl = uilabel(cg,'Text','(no custom initial profile loaded)','FontAngle','italic','FontSize',10);
H.customLbl.Layout.Row = 17;  H.customLbl.Layout.Column = [1 2];
H.useCustomInit = uicheckbox(cg,'Text','Use loaded profile as initial condition','Value',false, ...
    'Enable',false,'ValueChangedFcn',@onParam);
H.useCustomInit.Layout.Row = 18;  H.useCustomInit.Layout.Column = [1 2];

% Boundary conditions (see diffusion_core): the rim is always a Dirichlet melt
% reservoir; this selects the far end of the traverse. no-flux and fixed-core
% bracket the plausible interior behaviour for a partial profile.
addLabel(cg,19,1,'Boundary conditions');
H.bc = uidropdown(cg,'Items',{'Core: no-flux (partial)','Core: fixed at initial (partial)','Rim-to-rim (complete)'}, ...
    'ItemsData',{'noflux','fixed','rimrim'},'Value','noflux','ValueChangedFcn',@onParam);
H.bc.Layout.Row = 19;  H.bc.Layout.Column = 2;
H.upwind = uicheckbox(cg,'Text','Upwind advection (vs centered)','Value',false);
H.upwind.Layout.Row = 20;  H.upwind.Layout.Column = [1 2];
H.smooth = addNum(cg,21,'An smooth window',1,@onSmooth);

H.t1 = addNum(cg,22,'Time 1 (yr)',0.3,[]);
H.t2 = addNum(cg,23,'Time 2 (yr)',1.37,[]);
H.t3 = addNum(cg,24,'Time 3 (yr)',13.7,[]);

H.runBtn = uibutton(cg,'Text','Run forward model','BackgroundColor',[0.80 0.90 0.80],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onRunForward);
H.runBtn.Layout.Row = 25;  H.runBtn.Layout.Column = [1 2];
H.exportBtn = uibutton(cg,'Text','Export figures (PDF)','BackgroundColor',[0.92 0.90 0.98],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onExport);
H.exportBtn.Layout.Row = 26;  H.exportBtn.Layout.Column = [1 2];
H.saveBtn = uibutton(cg,'Text','Save longest-time profile...','BackgroundColor',[0.90 0.95 0.85],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onSaveProfile);
H.saveBtn.Layout.Row = 27;  H.saveBtn.Layout.Column = [1 2];

H.status = uilabel(cg,'Text','Load a profile folder or test dataset to begin.','WordWrap','on');
H.status.Layout.Row = 28;  H.status.Layout.Column = [1 2];
H.result = uilabel(cg,'Text','','WordWrap','on','FontWeight','bold','FontSize',13);
H.result.Layout.Row = 29;  H.result.Layout.Column = [1 2];

updateCustomEnable();

% ---- right: tabbed plots -------------------------------------------------
tg = uitabgroup(G);  tg.Layout.Column = 2;  tg.Layout.Row = 2;
tabP = uitab(tg,'Title','Partitioning');
H.tlP = tiledlayout(tabP,3,2,'Padding','compact','TileSpacing','compact');
H.axP1  = nexttile(H.tlP,1);          % RTlnK vs An
H.axP3  = nexttile(H.tlP,2);          % Mg melt vs x
H.axP2  = nexttile(H.tlP,3,[1 2]);    % Mg plag vs x
H.axPAn = nexttile(H.tlP,5,[1 2]);    % An vs x

tabF = uitab(tg,'Title','Forward model');
% outer 1x2; LEFT = flush vertical stack of distance profiles (no spacing,
% shared x-axis, tick labels only on the bottom panel); RIGHT = An-space plots
H.tlF  = tiledlayout(tabF,1,2,'Padding','compact','TileSpacing','compact');
H.tlFL = tiledlayout(H.tlF,4,1,'TileSpacing','none','Padding','tight');
H.tlFL.Layout.Tile = 1;
H.axF1  = nexttile(H.tlFL);           % Mg snapshots            (stack, top)
H.axFAn = nexttile(H.tlFL);           % An vs x
H.axFu  = nexttile(H.tlFL);           % fictive-melt snapshots
H.axFPe = nexttile(H.tlFL);           % cell Peclet |V|dx/D     (stack, bottom)
H.tlFR = tiledlayout(H.tlF,2,1,'TileSpacing','compact','Padding','tight');
H.tlFR.Layout.Tile = 2;
H.axFMgAn = nexttile(H.tlFR);         % Mg(plag) vs An           (right, top)
H.axFK    = nexttile(H.tlFR);         % An vs RTlnK w/ model pts (right, bottom)
linkaxes([H.axF1 H.axFAn H.axFu H.axFPe],'x');

setRunEnabled(false);

% In a compiled build (MATLAB Runtime) the process would exit as soon as this
% function returns; keep it alive until the window is closed.
if isdeployed, uiwait(fig); end

% ===================== loading & navigation ===============================
    function onLoadFolder(~,~)
        folder = uigetdir(pwd,'Select a profile folder (with An.mat and x.mat)');
        if isequal(folder,0), return; end
        need = {'An.mat','x.mat'};
        miss = need(~isfile(fullfile(folder,need)));
        if ~isempty(miss)
            uialert(fig,sprintf('Folder is missing: %s',strjoin(miss,', ')),'Load error');
            return;
        end
        Anv = load(fullfile(folder,'An.mat'));  Anv = Anv.An;
        xv  = load(fullfile(folder,'x.mat'));   xv  = xv.x;
        if numel(Anv) ~= numel(xv)
            uialert(fig,sprintf(['Data length mismatch: An=%d, x=%d.\n' ...
                'An and x must have the same number of points.'],numel(Anv),numel(xv)),'Load error');
            return;
        end
        [~,name] = fileparts(folder);
        prof = struct('name',name,'x',xv(:),'An_raw',Anv(:));
        D.profiles = prof;  D.np = 1;  D.folder = folder;
        gotoProfile(1);
    end

    function onLoadSheet(~,~)
        [fn,fp] = uigetfile({'*.xlsx;*.xls;*.csv','Profile spreadsheet'}, ...
                            'Select a cleaned profile spreadsheet');
        if isequal(fn,0), return; end
        file = fullfile(fp,fn);
        try
            T = readtable(file,'VariableNamingRule','preserve');
        catch e
            uialert(fig,['Could not read file: ' e.message],'Load error');  return;
        end
        if width(T) < 5
            uialert(fig,'Expected columns: spot, profile, Mg, x um, An (mol%).','Load error');
            return;
        end
        spot = string(T{:,1});  pnum = T{:,2};  xum = T{:,4};  Anm = T{:,5};
        ids = unique(pnum,'stable');
        prof = struct('name',{},'x',{},'An_raw',{});
        for i = 1:numel(ids)
            m = (pnum == ids(i));
            px = xum(m);  pAn = Anm(m);  psp = spot(m);
            [px,ord] = sort(px);  pAn = pAn(ord);  psp = psp(ord);
            nm = regexprep(psp(1),'[-_]*((ready)?spot|x)?\d+$','');  % strip trailing index
            prof(i).name = char(nm);
            prof(i).x = px(:);  prof(i).An_raw = pAn(:);
        end
        D.profiles = prof;  D.np = numel(prof);  D.folder = fp;
        gotoProfile(1);
        H.status.Text = sprintf('Loaded %d profiles from %s. Use Prev/Next to navigate.',D.np,fn);
    end

    % ----- load a previously-saved Mg profile as the initial condition -----
    % (e.g. the "Save longest-time profile" output of a prior episode), so a
    % new episode can diffuse onward from that exact shape with a new rim melt
    function onLoadInitProfile(~,~)
        if ~D.loaded
            H.status.Text = 'Load an An/x profile first.';
            return;
        end
        folder = uigetdir(D.folder,'Select a folder containing Mg_epma.mat (the profile to use as initial condition)');
        if isequal(folder,0), return; end
        f = fullfile(folder,'Mg_epma.mat');
        if ~isfile(f)
            uialert(fig,sprintf('No Mg_epma.mat found in:\n%s',folder),'Load error');
            return;
        end
        Mgv = load(f);  Mgv = Mgv.Mg_epma;
        if numel(Mgv) ~= numel(D.x)
            uialert(fig,sprintf(['Data length mismatch: loaded Mg has %d points, but the ' ...
                'current An/x profile has %d nodes. Load a profile on a matching grid.'], ...
                numel(Mgv),numel(D.x)),'Load error');
            return;
        end
        D.customMg = Mgv(:);
        D.customMgLoaded = true;
        H.useCustomInit.Enable = true;
        H.useCustomInit.Value  = true;
        H.customLbl.Text = sprintf('Custom initial profile loaded (%d nodes)',numel(Mgv));
        H.status.Text = 'Custom initial profile loaded and enabled.';
        drawPartition();
    end

    function onPrev(~,~), if D.loaded && D.cur > 1,    gotoProfile(D.cur-1); end, end
    function onNext(~,~), if D.loaded && D.cur < D.np, gotoProfile(D.cur+1); end, end

    function gotoProfile(idx)
        D.cur = idx;
        pr = D.profiles(idx);
        D.An_raw = pr.An_raw;
        D.An     = smoothAn(D.An_raw, H.smooth.Value);
        D.x      = pr.x;
        D.loaded = true;

        H.profLbl.Text = sprintf('%d/%d:  %s  (%d nodes)',idx,D.np,pr.name,numel(D.x));
        n = numel(D.x);
        maxNode = max(2,n-1);
        H.rim.Limits = [1 maxNode];
        H.rim.MajorTicks = [1 maxNode];
        H.rim.MajorTickLabels = {'1',num2str(maxNode)};
        if H.rim.Value > maxNode, H.rim.Value = 3; end
        H.rimEdit.Limits = [1 maxNode];  H.rimEdit.Value = H.rim.Value;
        H.rimLbl.Text = sprintf('rim_pos = %d',H.rim.Value);
        setRunEnabled(true);
        H.result.Text = '';
        Last.has = false;   % invalidate any previously saved-profile state
        D.customMg = [];  D.customMgLoaded = false;   % grid changed: any loaded initial profile is stale
        H.useCustomInit.Value = false;  H.useCustomInit.Enable = false;
        H.customLbl.Text = '(no custom initial profile loaded)';
        drawPartition();
        clearForward();
    end

% ===================== parameter callbacks ================================
    function onParam(~,~)
        updateCustomEnable();
        if D.loaded, drawPartition(); end
    end

    function onSmooth(~,~)
        if ~D.loaded, return; end
        D.An = smoothAn(D.An_raw, H.smooth.Value);
        drawPartition();
    end

    function onRim(~,~)
        H.rim.Value = round(H.rim.Value);
        H.rimEdit.Value = H.rim.Value;
        H.rimLbl.Text = sprintf('rim_pos = %d',H.rim.Value);
        if D.loaded, drawPartition(); end
    end
    function onRimEdit(~,~)
        v = max(H.rim.Limits(1),min(H.rim.Limits(2),round(H.rimEdit.Value)));
        H.rimEdit.Value = v;  H.rim.Value = v;
        H.rimLbl.Text = sprintf('rim_pos = %d',v);
        if D.loaded, drawPartition(); end
    end

    % ----- build the forward P struct (no Mg data involved) ----------------
    % RTlnK comes from compute_partitioning (a dummy Mg vector is passed: RTlnK
    % does not depend on Mg). The melt profiles are built from the two user
    % entries: rim melt Mg (final, eq. with rim) and interior melt Mg (initial).
    function P = makeForwardP()
        T = H.Tmean.Value + 273.15;
        n = numel(D.x);
        Pm = compute_partitioning(D.An,D.x,ones(n,1),T,H.model.Value,H.SiO2.Value,R, ...
            H.rim.Value,struct('A_custom',H.Acustom.Value,'B_custom',H.Bcustom.Value));
        q    = Pm.RTlnKMg_new./(R.*T);
        expq = exp(q);

        Mg_rim = H.MgRim.Value;   Mg_int = H.MgInt.Value;
        useCustom = D.customMgLoaded && H.useCustomInit.Value;

        if useCustom
            % use a previously-saved (e.g. already-diffused) Mg profile as the
            % actual initial condition, instead of reconstructing a rim/interior
            % step -- lets a new episode start from the exact shape a prior
            % forward run left behind, diffusing on toward the NEW rim melt
            C_plg_old  = D.customMg;
            C_liq_init = C_plg_old ./ expq;    % apparent melt of the loaded profile
            rp = round(H.rim.Value);           % kept only for the slider; no step is built
        else
            if bcComplete()
                rp = max(1, min(round(H.rim.Value), floor((n-1)/2)));
                C_liq_init = Mg_int.*ones(n,1);
                C_liq_init(1:rp)       = Mg_rim;
                C_liq_init(n-rp+1:end) = Mg_rim;
            else
                rp = max(1, min(round(H.rim.Value), n-1));
                C_liq_init = Mg_int.*ones(n,1);
                C_liq_init(1:rp) = Mg_rim;
            end
            C_plg_old = C_liq_init.*expq;
        end

        P.RTlnKMg_new      = Pm.RTlnKMg_new;
        P.C_Mg_liq_eq_rim  = Mg_rim;
        P.C_Mg_liq_eq      = Mg_rim.*ones(n,1);
        P.C_Mg_liq_initial = C_liq_init;
        P.C_Mg_plg_new     = Mg_rim.*expq;        % final (eq. with rim melt)
        P.C_Mg_plg_old     = C_plg_old;           % initial (pre-mixing), custom or reconstructed
        P.rim_pos          = rp;
        P.customInit       = useCustom;
    end

    % ----- partitioning preview (model curves only, no data) ---------------
    function P = drawPartition()
        P = makeForwardP();

        % dense An grid over the FULL 0-100 mol% range so exported panels share
        % identical axes across profiles (no rescaling for comparative figures)
        Tk  = H.Tmean.Value + 273.15;
        Ang = linspace(0,100,401)';
        Pg = compute_partitioning(Ang,linspace(0,1,401)',ones(401,1),Tk, ...
             H.model.Value,H.SiO2.Value,R,3, ...
             struct('A_custom',H.Acustom.Value,'B_custom',H.Bcustom.Value));
        cla(H.axP1);  hold(H.axP1,'on');
        plot(H.axP1,Ang,Pg.RTlnKMg_new./1e3,'-','LineWidth',1.4,'Color',col.dark);   % kJ/mol: no axis exponent
        xline(H.axP1,min(D.An),':','Color',col.navy,'LineWidth',1.0);   % profile An range
        xline(H.axP1,max(D.An),':','Color',col.navy,'LineWidth',1.0);
        hold(H.axP1,'off');
        xlim(H.axP1,[0 100]);  ylim(H.axP1,[-55 -15]);   % fixed frame for comparative figures
        xlabel(H.axP1,'An (mol%)');  ylabel(H.axP1,'RTlnK_{Mg} (kJ/mol)');
        title(H.axP1,'Partitioning model (dotted: profile An range)');

        cla(H.axP3);  hold(H.axP3,'on');
        plot(H.axP3,D.x,P.C_Mg_liq_initial,'-','LineWidth',1.6,'Color',col.dark);
        plot(H.axP3,D.x,P.C_Mg_liq_eq,'-','LineWidth',1.4,'Color',col.lightsea);
        if ~P.customInit
            % rim-step markers only make sense for the reconstructed step;
            % a loaded custom profile has no such step
            xline(H.axP3,D.x(P.rim_pos),'--','Color',col.red,'LineWidth',1.2,'Label','rim step');
            if bcComplete()
                xline(H.axP3,D.x(numel(D.x)-P.rim_pos+1),'--','Color',col.red,'LineWidth',1.2,'Label','rim step');
            end
        end
        hold(H.axP3,'off');
        xlabel(H.axP3,'x (um)');  ylabel(H.axP3,'Fictive melt Mg (wt.%)');
        if P.customInit
            title(H.axP3,'Melt Mg (apparent, from loaded initial profile / final from rim value)');
            legend(H.axP3,{'initial (apparent, loaded)','eq. with rim (final)'},'Location','best');
        else
            title(H.axP3,'Melt Mg (initial step / final, from user values)');
            legend(H.axP3,{'initial step','eq. with rim (final)'},'Location','best');
        end
        padY(H.axP3);

        cla(H.axP2);  hold(H.axP2,'on');
        plot(H.axP2,D.x,P.C_Mg_plg_old,'-','LineWidth',1.6,'Color',col.dark);
        plot(H.axP2,D.x,P.C_Mg_plg_new,'-','LineWidth',1.6,'Color',col.lightsea);
        hold(H.axP2,'off');
        xlabel(H.axP2,'x (um)');  ylabel(H.axP2,'Mg_{pl} (wt%)');
        if P.customInit
            title(H.axP2,'Mg-in-plagioclase: loaded initial profile / final equilibrium');
            legend(H.axP2,{'initial (loaded)','final (eq.)'},'Location','best');
        else
            title(H.axP2,'Mg-in-plagioclase: initial / final equilibrium');
            legend(H.axP2,{'initial','final (eq.)'},'Location','best');
        end
        padY(H.axP2);

        drawAnProfile(H.axPAn);
    end

    function drawAnProfile(ax,stacked)
        if nargin < 2, stacked = false; end
        cla(ax);  hold(ax,'on');
        plot(ax,D.x,D.An_raw,'-o','LineWidth',1.0,'Color',col.sea, ...
             'MarkerFaceColor',col.navy,'MarkerEdgeColor',col.dark,'MarkerSize',3);
        plot(ax,D.x,D.An,'-','LineWidth',1.4,'Color',col.dark);
        hold(ax,'off');
        ylabel(ax,'An (mol%)');
        legend(ax,{'An raw','An smoothed'},'Location','best','FontSize',7);
        padY(ax);
        if stacked
            ax.XTickLabel = {};                 % ticks on the bottom panel only
        else
            xlabel(ax,'x (um)');
            title(ax,'Anorthite profile');
        end
    end

    function clearForward()
        for ax = [H.axF1 H.axFu H.axFAn H.axFMgAn H.axFPe H.axFK], cla(ax); title(ax,''); end
        title(H.axF1,'(run the forward model for this profile)');
    end

    % ----- forward run ------------------------------------------------------
    function onRunForward(~,~)
        if ~D.loaded, return; end
        times_yr = [H.t1.Value H.t2.Value H.t3.Value];
        keep = times_yr > 0;
        if ~any(keep)
            H.status.Text = 'Enter at least one positive time (years).';
            return;
        end
        times_yr = times_yr(keep);
        T = H.Tmean.Value + 273.15;
        H.status.Text = 'Running forward model...';  drawnow;
        P = drawPartition();
        fwd = diffusion_forward(D.An,D.x,P,T,R,times_yr.*365*24*3600, ...
                                bcComplete(),H.upwind.Value,bcCore(), ...
                                H.Dmodel.Value,H.aSiO2.Value);
        drawForward(P,fwd);
        tstr = strjoin(arrayfun(@(t) sprintf('%.3g yr',t/365),fwd.t_snap_days,'Uni',0),', ');
        H.result.Text = sprintf('Snapshots at %s  (dt = %.3g days)\n%s', tstr, fwd.dt/86400, ...
            dmodelText(H.Dmodel.Value,H.aSiO2.Value, ...
                       mg_diffusivity_check(H.Dmodel.Value,H.Tmean.Value,D.An,H.aSiO2.Value)));
        H.status.Text = 'Forward model done. See Forward model tab.';
        tg.SelectedTab = tabF;

        % keep the longest-time snapshot available for "Save longest-time profile"
        [~,iMax] = max(fwd.t_snap_days);
        Last.has  = true;
        Last.Mg   = fwd.c_snap(iMax,:);
        Last.days = fwd.t_snap_days(iMax);
    end

    % ----- save the longest-time snapshot as a new An/x/Mg_epma profile -----
    % (loadable back into this or either fitting GUI, e.g. to continue with a
    % new rim/interior melt value for a subsequent diffusion "episode")
    function onSaveProfile(~,~)
        if ~Last.has
            H.status.Text = 'Run the forward model first.';
            return;
        end
        folder = uigetdir(D.folder, sprintf(['Select or create a folder to save the ' ...
            't = %.3g yr profile (An.mat, x.mat, Mg_epma.mat)'], Last.days/365));
        if isequal(folder,0), return; end
        try
            saveProfileMat(folder, D.An_raw, D.x, Last.Mg);
            H.status.Text = sprintf('Saved profile (t = %.3g yr) to:\n%s', Last.days/365, folder);
        catch err
            H.status.Text = sprintf('Save failed: %s', err.message);
        end
    end

    function drawForward(P,fwd)
        nt = size(fwd.c_snap,1);
        labels = arrayfun(@(t) sprintf('t = %.3g yr',t/365),fwd.t_snap_days,'Uni',0);

        % set the linked x-range FIRST (limits are manual once axes are linked,
        % and auto y-limits only fit data inside the current x-window), with a
        % small buffer so thick lines are not clipped at the frame
        xr = [min(D.x) max(D.x)];  xpad = max(0.02*(xr(2)-xr(1)), 1);
        xlim(H.axF1,[xr(1)-xpad, xr(2)+xpad]);

        % --- left column: distance plots -----------------------------------
        cla(H.axF1);  hold(H.axF1,'on');
        plot(H.axF1,D.x,P.C_Mg_plg_old,'-','LineWidth',1.6,'Color',col.dark);
        plot(H.axF1,D.x,P.C_Mg_plg_new,'-','LineWidth',1.6,'Color',col.lightsea);
        for m = 1:nt
            plot(H.axF1,D.x,fwd.c_snap(m,:),'-','LineWidth',1.8,'Color',tcol{min(m,3)});
        end
        hold(H.axF1,'off');
        ylabel(H.axF1,'Mg_{pl} (wt%)');
        title(H.axF1,'Forward Mg evolution');
        legend(H.axF1,[{'initial','final (eq.)'},labels],'Location','best','FontSize',7);
        padY(H.axF1);
        H.axF1.XTickLabel = {};                 % stacked: ticks on bottom panel only

        drawAnProfile(H.axFAn,true);            % stacked variant (no title/x labels)

        cla(H.axFu);  hold(H.axFu,'on');
        plot(H.axFu,D.x,P.C_Mg_liq_initial,'-','LineWidth',1.4,'Color',col.dark);
        plot(H.axFu,D.x,P.C_Mg_liq_eq,'-','LineWidth',1.4,'Color',col.lightsea);
        for m = 1:nt
            plot(H.axFu,D.x,fwd.u_snap(m,:),'-','LineWidth',1.8,'Color',tcol{min(m,3)});
        end
        hold(H.axFu,'off');
        ylabel(H.axFu,'Fictive melt Mg (wt.%)');
        padY(H.axFu);
        H.axFu.XTickLabel = {};                 % stacked: ticks on bottom panel only

        Pe = abs(fwd.V).*fwd.hloc./fwd.DMg;    % local spacing (spots may be uneven)
        cla(H.axFPe);  hold(H.axFPe,'on');
        plot(H.axFPe,D.x,Pe,'-','LineWidth',1.5,'Color',col.red);
        yline(H.axFPe,2,'--','centered stability limit','LineWidth',1.1, ...
              'LabelVerticalAlignment','bottom');   % below the line: avoids the panel above
        hold(H.axFPe,'off');
        xlabel(H.axFPe,'x (um)');  ylabel(H.axFPe,'|V| dx / D');
        padY(H.axFPe);

        % --- right column: Mg vs An + An-RTlnK diagnostic --------------------
        % dense An grid over the FULL 0-100 mol% range (not just this profile's
        % span), shared by both right-column panels, so both plot the predicted
        % equilibrium Mg(An)/RTlnK(An) curves and share fixed axes across
        % profiles/exports -- no rescaling needed for comparative figures
        Tk  = H.Tmean.Value + 273.15;
        Ang = linspace(0,100,401)';
        Pg  = compute_partitioning(Ang,linspace(0,1,401)',ones(401,1),Tk, ...
              H.model.Value,H.SiO2.Value,R,3, ...
              struct('A_custom',H.Acustom.Value,'B_custom',H.Bcustom.Value));
        expq_g   = exp(Pg.RTlnKMg_new./(R.*Tk));
        Mg_eq_final_g = H.MgRim.Value .* expq_g;    % eq. with rim melt, any An
        Mg_eq_init_g  = H.MgInt.Value .* expq_g;    % eq. with interior melt, any An

        cla(H.axFMgAn);  hold(H.axFMgAn,'on');
        plot(H.axFMgAn,Ang,Mg_eq_init_g,'-','LineWidth',1.2,'Color',col.dark);
        plot(H.axFMgAn,Ang,Mg_eq_final_g,'-','LineWidth',1.2,'Color',col.lightsea);
        plot(H.axFMgAn,D.An,P.C_Mg_plg_old,'o','MarkerSize',3.5, ...
             'MarkerFaceColor',col.dark,'MarkerEdgeColor','none');
        for m = 1:nt
            plot(H.axFMgAn,D.An,fwd.c_snap(m,:),'o','MarkerSize',3.5, ...
                 'MarkerFaceColor',tcol{min(m,3)},'MarkerEdgeColor','none');
        end
        plot(H.axFMgAn,D.An,P.C_Mg_plg_new,'o','MarkerSize',3.5, ...
             'MarkerFaceColor',col.lightsea,'MarkerEdgeColor','none');
        hold(H.axFMgAn,'off');
        xlim(H.axFMgAn,[0 100]);   % fixed frame for comparative figures
        xlabel(H.axFMgAn,'An (mol%)');  ylabel(H.axFMgAn,'Mg_{pl} (wt%)');
        title(H.axFMgAn,'Mg vs An: initial / snapshots / final');
        padY(H.axFMgAn);

        % An vs apparent RTlnK = RT ln(C / C_melt_rim): equilibrium points lie
        % on the partitioning curve; disequilibrium = vertical offset from it
        rt  = @(c) R.*Tk.*log(c(:)./P.C_Mg_liq_eq_rim)./1e3;   % apparent RTlnK in kJ/mol
        % note: the initial is drawn first, so early snapshots that have not yet
        % moved will overplot (hide) it on the slow-diffusing limb -- expected
        cla(H.axFK);  hold(H.axFK,'on');
        plot(H.axFK,Ang,Pg.RTlnKMg_new./1e3,'-','LineWidth',1.3,'Color',[0.6 0.6 0.6]);
        plot(H.axFK,D.An,rt(P.C_Mg_plg_old),'o','MarkerSize',3.5, ...
             'MarkerFaceColor',col.dark,'MarkerEdgeColor','none');
        for m = 1:nt
            plot(H.axFK,D.An,rt(fwd.c_snap(m,:)),'o','MarkerSize',3.5, ...
                 'MarkerFaceColor',tcol{min(m,3)},'MarkerEdgeColor','none');
        end
        plot(H.axFK,D.An,rt(P.C_Mg_plg_new),'o','MarkerSize',3.5, ...
             'MarkerFaceColor',col.lightsea,'MarkerEdgeColor','none');
        hold(H.axFK,'off');
        xlim(H.axFK,[0 100]);  ylim(H.axFK,[-55 -15]);   % fixed frame, matches the Partitioning tab
        xlabel(H.axFK,'An (mol%)');  ylabel(H.axFK,'RTlnK_{Mg} apparent (kJ/mol)');
        title(H.axFK,'An vs RTlnK: approach to the partitioning curve');
    end

    % ----- export -----------------------------------------------------------
    function onExport(~,~)
        if ~D.loaded
            H.status.Text = 'Load a profile first.';
            return;
        end
        pname = matlab.lang.makeValidName(D.profiles(D.cur).name);
        fP = fullfile(D.folder,[pname '_forward_partitioning.pdf']);
        fF = fullfile(D.folder,[pname '_forward.pdf']);
        try
            exportgraphics(H.tlP,fP);
            exportgraphics(H.tlF,fF);
            H.status.Text = sprintf('Saved:\n%s\n%s',fP,fF);
        catch err
            H.status.Text = sprintf('PDF export failed: %s',err.message);
        end
    end

    % ----- small helpers ----------------------------------------------------
    function updateCustomEnable()
        s = matlab.lang.OnOffSwitchState(H.model.Value == 3);
        H.Acustom.Enable = s;  H.Bcustom.Enable = s;
        H.aSiO2.Enable = matlab.lang.OnOffSwitchState(~strcmp(H.Dmodel.Value,'vanorman2014'));
    end

    % one-line description of the diffusivity used, plus any range warning
    function txt = dmodelText(key,a,note)
        txt = ['D_Mg: ' DMODEL_ITEMS{strcmp(DMODEL_KEYS,key)}];
        if ~strcmp(key,'vanorman2014'), txt = sprintf('%s, aSiO2 = %.2f',txt,a); end
        if ~isempty(note), txt = sprintf('%s\n%s',txt,note); end
    end

    function setRunEnabled(tf)
        s = matlab.lang.OnOffSwitchState(tf);
        H.runBtn.Enable = s;  H.exportBtn.Enable = s;  H.saveBtn.Enable = s;
        H.model.Enable = s;  H.rim.Enable = s;  H.rimEdit.Enable = s;  H.loadInitBtn.Enable = s;
        H.prevNav.Enable = s;  H.nextNav.Enable = s;
    end

    % --- boundary-condition dropdown accessors -----------------------------
    % H.bc encodes the two arguments the solver expects: bothRim and coreBC.
    function tf=bcComplete()
        tf = strcmp(H.bc.Value,'rimrim');
    end
    function s=bcCore()
        if strcmp(H.bc.Value,'fixed'), s='fixed'; else, s='noflux'; end
    end
end

% ============ module-level UI builders ====================================
function addLabel(parent,row,coln,txt)
    l = uilabel(parent,'Text',txt);  l.Layout.Row = row;  l.Layout.Column = coln;
end

function f = addNum(parent,row,txt,val,cb)
    addLabel(parent,row,1,txt);
    f = uieditfield(parent,'numeric','Value',val);
    f.Layout.Row = row;  f.Layout.Column = 2;
    if ~isempty(cb), f.ValueChangedFcn = cb; end
end

function A = smoothAn(Araw,w)
% Gaussian smoothing of the An profile; window w<=1 returns the raw data.
    w = round(w);
    if w <= 1, A = Araw(:); else, A = smoothdata(Araw(:),'gaussian',w); end
end

function saveProfileMat(folder, Anv, xv, Mgv)
% Save a profile as An.mat / x.mat / Mg_epma.mat, loadable by any of these GUIs
% (e.g. to continue diffusion modeling from this profile in a new episode).
    An = Anv(:);
    x  = xv(:);
    Mg_epma = Mgv(:);
    save(fullfile(folder,'An.mat'),'An');
    save(fullfile(folder,'x.mat'),'x');
    save(fullfile(folder,'Mg_epma.mat'),'Mg_epma');
end

function padY(ax)
% Add ~5% vertical headroom so curves are not clipped at the axes edges.
% Re-enable autoscaling first: otherwise the manual limits set by a previous
% call are padded again on every redraw and the range grows without bound.
    f = 0.05;
    ylim(ax,'auto');
    yl = ylim(ax);
    if strcmp(ax.YScale,'log')
        if yl(1) > 0 && yl(2) > yl(1)
            r = (yl(2)/yl(1))^f;
            ylim(ax,[yl(1)/r, yl(2)*r]);
        end
    else
        r = yl(2) - yl(1);
        if r <= 0, r = max(abs(yl(1)),1); end
        ylim(ax,[yl(1)-f*r, yl(2)+f*r]);
    end
end
