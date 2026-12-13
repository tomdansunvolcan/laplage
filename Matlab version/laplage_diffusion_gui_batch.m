function laplage_diffusion_gui_batch
%LAPLAGE_DIFFUSION_GUI_BATCH  Bulk Mg-in-plagioclase diffusion chronometry.
%
%   Loads one cleaned spreadsheet containing many numbered profiles (columns:
%   spot | profile | Mg (ppm) | x um | An (mol%), plus an OPTIONAL 6th column
%   of per-spot Mg 1-stdev (ppm) used only for the plotted error bars on the
%   Mg-in-plagioclase-vs-x panels; blank cells, or the column being absent
%   entirely, fall back to the Mg sigma control -- the fit itself always uses
%   that single global sigma_c, unaffected by this column), lets you navigate
%   profile by profile (Prev/Next/Go-to), fit each one (Quick preview / Full
%   Monte Carlo) with per-profile parameters, or "Run all profiles" at once.
%   After every MC run the results are written to two CSVs next to the input
%   file:
%     <file>_MC_summary.csv     one row per profile: inputs + median/mean/std...
%     <file>_MC_timescales.csv  columns = profile names, rows = the N MC times
%   "Load parameters from CSV..." re-populates every matched profile's
%   settings from a prior *_MC_summary.csv (matched by profile name), so a
%   large batch can be tweaked and re-run without starting from scratch.
%
%   Mg is converted ppm->wt% on load; An is taken as mol% as stored. Uses
%   compute_partitioning.m and diffusion_core.m (shared with the single-run GUI).
%   Run with: laplage_diffusion_gui_batch

R = 8.3144621;
col = struct('dark','#001219','navy','#005F73','sea','#219EBC', ...
             'lightsea','#94D2BD','sun','#FFB703','lightred','#ff7366','red','#AE2012', ...
             'grey','#B0B0B0');
APP_NAME = laplage_appname();          % single source of truth; see laplage_appname.m
[DMODEL_KEYS, DMODEL_ITEMS, DMODEL_TIP] = mg_diffusivity_models();   % D_Mg dropdown contents

D = struct('loaded',false,'profiles',[],'np',0,'cur',1,'params',[], ...
           'visited',[],'results',[],'file','','summaryCSV','','rawCSV','');
H = struct();
Last = struct('has',false,'Mg',[],'time_days',0,'profIdx',0);  % best-fit profile last drawn
% private stream that only draws the automatic Monte Carlo seeds (blank "MC
% seed" box), so they are fresh in every session and independent of the
% global stream, which each MC run reseeds with its own (recorded) seed
seedStream = RandStream('mt19937ar','Seed','shuffle');

% ===================== build window =======================================
fig = uifigure('Name',[APP_NAME ' -- Batch fitting'],'Position',[60 50 1260 910]);
% Arial everywhere (incl. exported PDFs): set BEFORE children are created
set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial', ...
        'DefaultLegendFontName','Arial','DefaultConstantlineFontName','Arial');
G = uigridlayout(fig,[2 2]);  G.ColumnWidth = {320,'1x'};  G.RowHeight = {30,'1x'};

% ---- top: app name banner (edit laplage_appname.m to rename/re-version) ----
H.appName = uilabel(G,'Text',APP_NAME,'FontWeight','bold','FontSize',16,'FontColor',col.dark);
H.appName.Layout.Row = 1;  H.appName.Layout.Column = [1 2];

cp = uipanel(G,'Title','Controls','FontWeight','bold');  cp.Layout.Column = 1;  cp.Layout.Row = 2;
cg = uigridlayout(cp,[37 2]);
cg.RowHeight = {26,17,26,24,17,24, 24,24,24,24,24, 24,24,24, 34,24,24,24, 50, 26,17,20, 20,20,24,24,24,24,24,24, 26,26,26,26,26, 64,112};   % status, result: fixed (a '1x' row collapses to 0 once the grid scrolls)
cg.ColumnWidth = {145,'1x'};  cg.RowSpacing = 3;
cg.Scrollable = 'on';                  % keeps every control reachable on short screens

H.loadBtn = uibutton(cg,'Text','Load dataset (.xlsx)...','ButtonPushedFcn',@onLoad,'Tag','loadBtn');
H.loadBtn.Layout.Row = 1;  H.loadBtn.Layout.Column = [1 2];
H.dsLbl = uilabel(cg,'Text','(no dataset loaded)','FontAngle','italic');
H.dsLbl.Layout.Row = 2;  H.dsLbl.Layout.Column = [1 2];

H.loadParamsBtn = uibutton(cg,'Text','Load parameters from CSV...','ButtonPushedFcn',@onLoadParams,'Tag','loadParamsBtn');
H.loadParamsBtn.Layout.Row = 3;  H.loadParamsBtn.Layout.Column = [1 2];

H.prevNav = uibutton(cg,'Text','< Prev','ButtonPushedFcn',@onPrev);
H.prevNav.Layout.Row = 4;  H.prevNav.Layout.Column = 1;
H.nextNav = uibutton(cg,'Text','Next >','ButtonPushedFcn',@onNext);
H.nextNav.Layout.Row = 4;  H.nextNav.Layout.Column = 2;

H.profLbl = uilabel(cg,'Text','profile -/-','FontWeight','bold','Tag','profLbl');
H.profLbl.Layout.Row = 5;  H.profLbl.Layout.Column = [1 2];

H.jump = addNum(cg,6,'Go to profile #',1,@onJump);
H.jump.Tag = 'jump';

addLabel(cg,7,1,'Partition model');
H.model = uidropdown(cg,'Items',{'Bindeman 1998','Mutch 2022','Custom','Dohmen & Blundy 2014'}, ...
    'ItemsData',[1 2 3 4],'Value',1,'ValueChangedFcn',@onParam,'Tag','model');
H.model.Layout.Row = 7;  H.model.Layout.Column = 2;

H.Acustom = addNum(cg,8,'Custom A',-34100,@onParam);
H.Bcustom = addNum(cg,9,'Custom B',-17400,@onParam);
H.SiO2    = addNum(cg,10,'SiO2 melt (wt%)',65,@onParam);
H.SiO2.Tag = 'SiO2';
H.Tmean   = addNum(cg,11,'T mean (C)',970,@onParam);
H.Tmean.Tag = 'Tmean';
H.Tsig    = addNum(cg,12,'T sigma (C)',50,[]);

% Mg diffusivity model (see mg_diffusivity.m). aSiO2 is only used by Faak and
% Audetat; Van Orman et al. (2014) experiments were buffered near aSiO2 = 1.
addLabel(cg,13,1,'D_Mg model');
H.Dmodel = uidropdown(cg,'Items',DMODEL_ITEMS,'ItemsData',DMODEL_KEYS, ...
    'Value','vanorman2014','ValueChangedFcn',@onParam,'Tag','Dmodel', ...
    'Tooltip',DMODEL_TIP);
H.Dmodel.Layout.Row = 13;  H.Dmodel.Layout.Column = 2;
H.aSiO2   = addNum(cg,14,'aSiO2 (for D_Mg)',1,@onParam);
H.aSiO2.Limits = [0.01 1];  H.aSiO2.Tag = 'aSiO2';
H.aSiO2.Tooltip = 'Silica activity relative to quartz (1 = quartz-saturated). Used by the Faak and Audetat diffusivity models only.';

addLabel(cg,15,1,'rim_pos (nodes)');
H.rim = uislider(cg,'Limits',[1 10],'Value',3,'MajorTicks',[1 10],'MajorTickLabels',{'1','10'}, ...
    'ValueChangedFcn',@onRim,'Tag','rim');
H.rim.Layout.Row = 15;  H.rim.Layout.Column = 2;
H.rimLbl = uilabel(cg,'Text','rim_pos = 3','FontWeight','bold');
H.rimLbl.Layout.Row = 16;  H.rimLbl.Layout.Column = 1;
H.rimEdit = uieditfield(cg,'numeric','Value',3,'Limits',[1 10],'RoundFractionalValues','on', ...
    'ValueChangedFcn',@onRimEdit,'Tag','rimEdit');
H.rimEdit.Layout.Row = 16;  H.rimEdit.Layout.Column = 2;

H.dMgRim  = addNum(cg,17,'Rim melt offset (wt%)',0,@onParam);
H.dMgInit = addNum(cg,18,'Interior melt offset (wt%)',0,@onParam);
% read-only readout of the rim/interior fictive melt actually used (base value
% from the data + the offset above), so an exact value can be targeted by
% setting offset = target - base. Updated by drawPartition.
H.meltLbl = uilabel(cg,'Text','','FontSize',11,'FontColor',col.dark,'WordWrap','on', ...
    'Tooltip','Fictive melt Mg used for the rim and the initial interior: base value from the data + offset. To target an exact value, set offset = target - base.');
H.meltLbl.Layout.Row = 19;  H.meltLbl.Layout.Column = [1 2];

H.useInitBtn = uibutton(cg,'Text','Use fits as step-2 initial condition','BackgroundColor',[0.90 0.95 0.85],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onUseAsInit);
H.useInitBtn.Layout.Row = 20;  H.useInitBtn.Layout.Column = [1 2];
H.customLbl = uilabel(cg,'Text','(no step-2 initial profiles set)','FontAngle','italic');
H.customLbl.Layout.Row = 21;  H.customLbl.Layout.Column = [1 2];
H.useCustomInit = uicheckbox(cg,'Text','Use these as the initial condition (step 2)', ...
    'Value',false,'Enable','off','ValueChangedFcn',@onParam);
H.useCustomInit.Layout.Row = 22;  H.useCustomInit.Layout.Column = [1 2];

% Boundary conditions. The rim (node 1) is always a Dirichlet melt reservoir;
% this control selects what happens at the far end of the traverse:
%   noflux -> Neumann interior (partial profile, default)
%   fixed  -> Dirichlet interior pinned at the inferred initial core
%   rimrim -> complete profile, far end is a second rim
% noflux and fixed bracket the plausible interior behaviour; compare them when
% the bc_influence diagnostic is large (see diffusion_core).
addLabel(cg,23,1,'Boundary conditions');
H.bc = uidropdown(cg,'Items',{'Core: no-flux (partial)','Core: fixed at initial (partial)','Rim-to-rim (complete)'}, ...
    'ItemsData',{'noflux','fixed','rimrim'},'Value','noflux','ValueChangedFcn',@onParam);
H.bc.Layout.Row = 23;  H.bc.Layout.Column = 2;
H.upwind = uicheckbox(cg,'Text','Upwind advection (vs centered)','Value',false);
H.upwind.Layout.Row = 24;  H.upwind.Layout.Column = [1 2];
H.smooth  = addNum(cg,25,'An smooth window',1,@onParam);   % Gaussian window; 1 = none (default)
H.sigMg   = addNum(cg,26,'Mg sigma (wt%)',0.0020,@onParam); % = sigma_c in the misfit; also sets the plotted error bars
H.sigx    = addNum(cg,27,'Spatial sigma_x (um)',0,[]);     % 0 = concentration-only RMSD
H.dur     = addNum(cg,28,'Duration (yr)',10,[]);
H.N       = addNum(cg,29,'N samples',1000,[]);
% Monte Carlo seed: blank = a new random seed for every run (reported with the
% result and saved in the summary CSV); a number makes the run reproducible
H.seed    = addNum(cg,30,'MC seed (blank = auto)',0,[]);
H.seed.AllowEmpty = 'on';  H.seed.Value = [];
H.seed.Limits = [0 2^32-1];  H.seed.RoundFractionalValues = 'on';  H.seed.Tag = 'seed';
H.seed.Tooltip = ['Random seed for the Monte Carlo. Leave blank for a new seed each run; the seed used ' ...
    'is shown with the result and saved in the summary CSV. Enter that number to reproduce a run exactly. ' ...
    'Profiles run with the same seed share the same random draws.'];

H.previewBtn = uibutton(cg,'Text','Quick preview (1 fit)','BackgroundColor',[0.85 0.92 1],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onPreview);
H.previewBtn.Layout.Row = 31;  H.previewBtn.Layout.Column = [1 2];
H.mcBtn = uibutton(cg,'Text','Full Monte Carlo (this profile)','BackgroundColor',[0.80 0.90 0.80],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onFullMC);
H.mcBtn.Layout.Row = 32;  H.mcBtn.Layout.Column = [1 2];
H.runAllBtn = uibutton(cg,'Text','Run ALL profiles','BackgroundColor',[0.95 0.85 0.70],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onRunAll);
H.runAllBtn.Layout.Row = 33;  H.runAllBtn.Layout.Column = [1 2];

H.exportBtn = uibutton(cg,'Text','Export figures (PDF)','BackgroundColor',[0.92 0.90 0.98],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onExport);
H.exportBtn.Layout.Row = 34;  H.exportBtn.Layout.Column = [1 2];

H.saveBtn = uibutton(cg,'Text','Save best-fit profile...','BackgroundColor',[0.90 0.95 0.85],'FontColor',[0 0 0], ...
    'ButtonPushedFcn',@onSaveProfile);
H.saveBtn.Layout.Row = 35;  H.saveBtn.Layout.Column = [1 2];

H.status = uilabel(cg,'Text','Load a cleaned .xlsx to begin.','WordWrap','on','Tag','status');
H.status.Layout.Row = 36;  H.status.Layout.Column = [1 2];
H.result = uilabel(cg,'Text','','WordWrap','on','FontWeight','bold','FontSize',13,'Tag','result');
H.result.Layout.Row = 37;  H.result.Layout.Column = [1 2];

updateCustomEnable();

% ---- right: tabbed plots -------------------------------------------------
tg = uitabgroup(G);  tg.Layout.Column = 2;  tg.Layout.Row = 2;
tabP = uitab(tg,'Title','Partitioning');
H.tlP = tiledlayout(tabP,3,2,'Padding','compact','TileSpacing','compact');
H.axP1  = nexttile(H.tlP,1);
H.axP3  = nexttile(H.tlP,2);
H.axP2  = nexttile(H.tlP,3,[1 2]);
H.axPAn = nexttile(H.tlP,5,[1 2]);
tabD = uitab(tg,'Title','Diffusion output');
% outer 1x2; LEFT = flush vertical stack of distance profiles (no spacing,
% shared x-axis, tick labels only on the bottom panel); RIGHT = misfit + MC
H.tlD  = tiledlayout(tabD,1,2,'Padding','compact','TileSpacing','compact');
H.tlDL = tiledlayout(H.tlD,3,1,'TileSpacing','none','Padding','tight');
H.tlDL.Layout.Tile = 1;
H.axD1  = nexttile(H.tlDL);           % Mg fit           (stack, top)
H.axDAn = nexttile(H.tlDL);           % An vs x
H.axDu  = nexttile(H.tlDL);           % fictive-melt fit (stack, bottom)
H.tlDR = tiledlayout(H.tlD,2,1,'TileSpacing','compact','Padding','tight');
H.tlDR.Layout.Tile = 2;
H.axD2  = nexttile(H.tlDR);           % misfit vs time   (right, top)
H.axD3  = nexttile(H.tlDR);           % MC histogram     (right, bottom)
linkaxes([H.axD1 H.axDAn H.axDu],'x');

setRunEnabled(false);

% In a compiled build (MATLAB Runtime) the process would exit as soon as this
% function returns; keep it alive until the window is closed.
if isdeployed, uiwait(fig); end

% ===================== load & navigation ==================================
    function onLoad(~,~)
        [fn,fp] = uigetfile({'*.xlsx;*.xls','Excel spreadsheet'},'Select a cleaned profile spreadsheet');
        if isequal(fn,0), return; end
        file = fullfile(fp,fn);
        try
            T = readtable(file,'VariableNamingRule','preserve');
        catch e
            uialert(fig,['Could not read file: ' e.message],'Load error');  return;
        end
        if width(T) < 5
            uialert(fig,'Expected columns: spot, profile, Mg (ppm), x um, An (mol%).','Load error');  return;
        end
        spot=string(T{:,1});  pnum=T{:,2};  Mgppm=T{:,3};  xum=T{:,4};  Anm=T{:,5};
        % optional 6th column: per-spot Mg 1-stdev (ppm). Missing column or
        % blank cells fall back to the user-entered Mg sigma control (see
        % effSigma), used only for plotted error bars -- the fit itself still
        % uses the single global sigma_c control, unchanged.
        if width(T) >= 6
            raw6 = T{:,6};
            if iscell(raw6) || isstring(raw6), Mgsig_ppm = str2double(string(raw6));
            else, Mgsig_ppm = double(raw6); end
        else
            Mgsig_ppm = nan(height(T),1);
        end
        ids = unique(pnum,'stable');  np = numel(ids);
        prof = struct('num',{},'name',{},'x',{},'An_raw',{},'Mg',{},'MgSig',{},'customMg',{},'customMgLoaded',{});
        for i = 1:np
            m = (pnum==ids(i));
            px=xum(m); pMg=Mgppm(m); pAn=Anm(m); psp=spot(m); psig=Mgsig_ppm(m);
            [px,ord]=sort(px);  pMg=pMg(ord);  pAn=pAn(ord);  psp=psp(ord);  psig=psig(ord);
            nm = regexprep(psp(1),'[-_]*(ready)?spot\d+$','');   % derive profile name
            prof(i).num=ids(i);  prof(i).name=char(nm);
            prof(i).x=px(:);  prof(i).An_raw=pAn(:);              % An smoothed on the fly
            prof(i).Mg=pMg(:)./1e4;                              % ppm -> wt%
            prof(i).MgSig=psig(:)./1e4;                          % ppm -> wt%, NaN where blank/absent
            prof(i).customMg=[];  prof(i).customMgLoaded=false;   % step-2 initial condition (none yet)
        end
        D.profiles=prof;  D.np=np;  D.file=file;
        D.params=repmat(defaultParams(),np,1);
        D.visited=false(np,1);
        D.results=repmat(struct('has',false,'name','','t_all',[],'cbest',[],'summary',[]),np,1);
        for i=1:np, D.results(i).name=prof(i).name; end
        [fdir,fbase]=fileparts(file);
        D.summaryCSV=fullfile(fdir,[fbase '_MC_summary.csv']);
        D.rawCSV    =fullfile(fdir,[fbase '_MC_timescales.csv']);
        D.loaded=true;  D.cur=1;  D.visited(1)=true;
        Last.has=false;   % invalidate any previously saved-profile state (new dataset)
        H.useCustomInit.Value=false;  H.useCustomInit.Enable='off';
        H.customLbl.Text='(no step-2 initial profiles set)';
        H.dsLbl.Text=sprintf('%s  (%d profiles)',fn,np);
        H.jump.Limits=[1 np];
        setRunEnabled(true);
        loadControls(1);  updateNavLabel();  drawPartition();  clearDiffusion();
        H.status.Text=sprintf('Loaded %d profiles.\nCSV outputs:\n%s\n%s',np,D.summaryCSV,D.rawCSV);
        H.result.Text='';
    end

    % ----- reload a prior run's per-profile parameters from a *_MC_summary.csv
    % (this codebase's or the Python port's -- same column convention), so a
    % batch of e.g. 40 profiles can be re-run after tweaking a few settings
    % instead of starting every profile over from scratch. Matches rows to
    % the currently-loaded dataset by profile NAME (case-insensitive,
    % trimmed); rows whose name is not found are skipped and reported.
    function onLoadParams(~,~)
        if ~D.loaded
            H.status.Text = 'Load a dataset first.';
            return;
        end
        [fn,fp] = uigetfile({'*.csv','MC summary CSV'},'Select a previously saved *_MC_summary.csv');
        if isequal(fn,0), return; end
        file = fullfile(fp,fn);
        try
            Tp = readtable(file,'VariableNamingRule','preserve');
        catch e
            uialert(fig,['Could not read file: ' e.message],'Load error');  return;
        end
        req = {'name','part_model','SiO2_wt','T_mean_C','T_sigma_K','sigma_Mg_wt','sigma_x_um', ...
               'rim_pos','An_smooth','complete_BC','upwind','dMg_rim_wt','dMg_init_wt', ...
               'A_custom','B_custom','N','duration_yr'};
        miss = req(~ismember(req,Tp.Properties.VariableNames));
        if ~isempty(miss)
            uialert(fig,sprintf('CSV is missing expected column(s): %s',strjoin(miss,', ')),'Load error');
            return;
        end
        % core_BC is optional so that summary CSVs written before the interior
        % boundary option existed still load; missing means the old behaviour.
        hasCoreBC = ismember('core_BC',Tp.Properties.VariableNames);
        % D_model / aSiO2 are optional too: CSVs written before the diffusivity
        % dropdown existed were all run with Van Orman et al. (2014).
        hasDmodel = ismember('D_model',Tp.Properties.VariableNames);
        hasASiO2  = ismember('aSiO2',Tp.Properties.VariableNames);
        hasSeed   = ismember('seed',Tp.Properties.VariableNames) && isnumeric(Tp.seed);
        fileNames = lower(strtrim(string(Tp.name)));
        curNames  = lower(strtrim(string({D.profiles.name})));
        nMatched = 0;  unmatched = {};
        for r = 1:height(Tp)
            idx = find(curNames == fileNames(r), 1);
            if isempty(idx)
                unmatched{end+1} = char(Tp.name(r)); %#ok<AGROW>
                continue;
            end
            p.model    = Tp.part_model(r);
            p.Acustom  = Tp.A_custom(r);
            p.Bcustom  = Tp.B_custom(r);
            p.SiO2     = Tp.SiO2_wt(r);
            p.Tmean    = Tp.T_mean_C(r);
            p.Tsig     = Tp.T_sigma_K(r);
            p.rim      = Tp.rim_pos(r);
            p.dMgRim   = Tp.dMg_rim_wt(r);
            p.dMgInit  = Tp.dMg_init_wt(r);
            p.smooth   = Tp.An_smooth(r);
            p.complete = toLogical(Tp.complete_BC(r));
            if hasCoreBC, p.coreBC = normCoreBC(Tp.core_BC(r)); else, p.coreBC = 'noflux'; end
            if hasDmodel, p.Dmodel = normDmodel(Tp.D_model(r),DMODEL_KEYS); else, p.Dmodel = 'vanorman2014'; end
            if hasASiO2 && isfinite(Tp.aSiO2(r)), p.aSiO2 = Tp.aSiO2(r); else, p.aSiO2 = 1; end
            p.upwind   = toLogical(Tp.upwind(r));
            p.sigMg    = Tp.sigma_Mg_wt(r);
            p.sigx     = Tp.sigma_x_um(r);
            p.dur      = Tp.duration_yr(r);
            p.N        = Tp.N(r);
            % seed is optional (older CSVs have none -> automatic seed). A
            % loaded seed reproduces that profile's earlier run exactly.
            if hasSeed && isfinite(Tp.seed(r)), p.seed = Tp.seed(r); else, p.seed = []; end
            D.params(idx)  = p;
            D.visited(idx) = true;   % protects the loaded values from onRunAll's "inherit current" fallback
            nMatched = nMatched + 1;
        end
        loadControls(D.cur);  drawPartition();   % refresh the currently-shown profile, if it was updated
        msg = sprintf('Loaded parameters for %d/%d profile(s) from %s.',nMatched,height(Tp),fn);
        if ~isempty(unmatched)
            msg = sprintf('%s\n%d name(s) in the file were not found in the current dataset: %s', ...
                msg,numel(unmatched),strjoin(unmatched,', '));
        end
        H.status.Text = msg;
    end

    function onPrev(~,~), if D.loaded && D.cur>1,    gotoProfile(D.cur-1); end, end
    function onNext(~,~), if D.loaded && D.cur<D.np, gotoProfile(D.cur+1); end, end
    function onJump(~,~)
        if ~D.loaded, return; end
        gotoProfile(min(max(round(H.jump.Value),1),D.np));
    end

    function gotoProfile(idx)
        saveControls(D.cur);
        if ~D.visited(idx), D.params(idx)=D.params(D.cur); end   % inherit last-used
        D.cur=idx;  D.visited(idx)=true;
        loadControls(idx);  updateNavLabel();
        Pref = drawPartition();
        if D.results(idx).has
            pr=D.profiles(idx);  An=curAn();  Tmu=H.Tmean.Value+273.15;  dur=H.dur.Value*365*24*3600;
            oref=diffusion_core(An,pr.x,pr.Mg,Pref,Tmu,R,dur,bcComplete(),H.upwind.Value,H.sigMg.Value,H.sigx.Value,bcCore(),H.Dmodel.Value,H.aSiO2.Value);
            drawDiffusion(Pref,oref,D.results(idx).cbest,D.results(idx).t_all);
            H.result.Text=resultText(D.results(idx).summary);
        else
            % no stored (Full MC) result for this profile: clear the diffusion
            % tab AND invalidate any "Save best-fit profile" state left over
            % from a different profile (a Quick preview on the old profile does
            % not persist across navigation, so neither should the save target)
            clearDiffusion();  H.result.Text='';
            Last.has=false;
        end
    end

    function updateNavLabel()
        pr=D.profiles(D.cur);
        H.profLbl.Text=sprintf('profile %d/%d:  %s  (%d nodes)',D.cur,D.np,pr.name,numel(pr.x));
        H.jump.Value=D.cur;
    end

% ===================== parameter memory ===================================
    function p = defaultParams()
        p=struct('model',1,'Acustom',-34100,'Bcustom',-17400,'SiO2',65, ...
                 'Tmean',970,'Tsig',50,'rim',3,'dMgRim',0,'dMgInit',0, ...
                 'smooth',1,'complete',false,'coreBC','noflux','upwind',false,'sigMg',0.0020,'sigx',0,'dur',10,'N',1000, ...
                 'Dmodel','vanorman2014','aSiO2',1,'seed',[]);
    end
    function saveControls(idx)
        p=D.params(idx);
        p.model=H.model.Value; p.Acustom=H.Acustom.Value; p.Bcustom=H.Bcustom.Value;
        p.SiO2=H.SiO2.Value; p.Tmean=H.Tmean.Value; p.Tsig=H.Tsig.Value;
        p.Dmodel=H.Dmodel.Value; p.aSiO2=H.aSiO2.Value;
        p.rim=round(H.rim.Value); p.dMgRim=H.dMgRim.Value; p.dMgInit=H.dMgInit.Value;
        p.smooth=H.smooth.Value; p.complete=bcComplete(); p.coreBC=bcCore(); p.upwind=H.upwind.Value;
        p.sigMg=H.sigMg.Value; p.sigx=H.sigx.Value; p.dur=H.dur.Value; p.N=H.N.Value;
        p.seed=H.seed.Value;                 % [] = automatic seed
        D.params(idx)=p;
    end
    function loadControls(idx)
        p=D.params(idx);
        H.model.Value=p.model; H.Acustom.Value=p.Acustom; H.Bcustom.Value=p.Bcustom;
        H.SiO2.Value=p.SiO2; H.Tmean.Value=p.Tmean; H.Tsig.Value=p.Tsig;
        H.Dmodel.Value=p.Dmodel; H.aSiO2.Value=p.aSiO2;
        H.dMgRim.Value=p.dMgRim; H.dMgInit.Value=p.dMgInit;
        H.smooth.Value=p.smooth; H.upwind.Value=p.upwind;
        if p.complete, H.bc.Value='rimrim'; else, H.bc.Value=p.coreBC; end
        H.sigMg.Value=p.sigMg; H.sigx.Value=p.sigx; H.dur.Value=p.dur; H.N.Value=p.N;
        H.seed.Value=p.seed;
        nodes=numel(D.profiles(idx).x);
        maxNode=max(2,nodes-1);
        H.rim.Limits=[1 maxNode];
        H.rim.MajorTicks=[1 maxNode];
        H.rim.MajorTickLabels={'1',num2str(maxNode)};
        rimv=min(max(round(p.rim),1),maxNode);
        H.rim.Value=rimv;
        H.rimEdit.Limits=[1 maxNode];  H.rimEdit.Value=rimv;
        H.rimLbl.Text=sprintf('rim_pos = %d',rimv);
        updateCustomEnable();
    end

% ===================== callbacks (params/plots) ===========================
    function onParam(~,~)
        updateCustomEnable();
        if D.loaded, drawPartition(); end
    end
    function onRim(~,~)
        H.rim.Value=round(H.rim.Value);
        H.rimEdit.Value=H.rim.Value;
        H.rimLbl.Text=sprintf('rim_pos = %d',H.rim.Value);
        if D.loaded, drawPartition(); end
    end
    function onRimEdit(~,~)
        v=max(H.rim.Limits(1),min(H.rim.Limits(2),round(H.rimEdit.Value)));
        H.rimEdit.Value=v;  H.rim.Value=v;
        H.rimLbl.Text=sprintf('rim_pos = %d',v);
        if D.loaded, drawPartition(); end
    end

    function showMeltValues(P)
    % rim and interior fictive melt as used, split into base (from data) + offset
        uRim = P.C_Mg_liq_eq_rim;  dR = H.dMgRim.Value;
        s = {sprintf('Rim melt: %.4f wt%%  (%.4f %+.4f)',uRim,uRim-dR,dR)};
        if isfield(P,'customInit') && P.customInit
            s{end+1} = 'Interior melt: loaded step-2 profile (offset unused)';
        else
            uInt = P.C_Mg_liq_initial(min(P.rim_pos+1,numel(P.C_Mg_liq_initial)));  dI = H.dMgInit.Value;
            s{end+1} = sprintf('Interior melt: %.4f wt%%  (%.4f %+.4f)',uInt,uInt-dI,dI);
        end
        s{end+1} = sprintf('Rim plag (eq. with rim melt): %.4f wt%%',P.C_Mg_plg_new(1));
        H.meltLbl.Text = s;
    end
    function P = drawPartition()
        pr=D.profiles(D.cur);  An=curAn();
        T=H.Tmean.Value+273.15;
        P=computeP(An,pr.x,pr.Mg,T,H.model.Value,H.SiO2.Value,H.rim.Value,getOpts(), ...
                   pr.customMg,H.useCustomInit.Value);
        showMeltValues(P);

        % dense An grid so the partitioning law plots as a clean curve (the
        % profile's own An values are unordered, so joining them zigzags)
        Ang = linspace(min(An),max(An),200)';
        if Ang(1) == Ang(end), Ang = Ang(1) + linspace(-1,1,200)'; end
        Pg = compute_partitioning(Ang,linspace(0,1,200)',ones(200,1),T, ...
             H.model.Value,H.SiO2.Value,R,3,getOpts());
        cla(H.axP1); hold(H.axP1,'on');
        plot(H.axP1,Ang,Pg.RTlnKMg_new./1e3,'-','LineWidth',1.4,'Color',col.dark);   % kJ/mol: no axis exponent
        plot(H.axP1,An,P.RTlnKMg_EPMA./1e3,'o','MarkerFaceColor',col.sun,'MarkerEdgeColor',col.dark,'MarkerSize',5);
        hold(H.axP1,'off');
        xlabel(H.axP1,'An (mol%)'); ylabel(H.axP1,'RTlnK_{Mg} (kJ/mol)');
        title(H.axP1,'Partitioning: modeled (line) vs EPMA (points)');
        legend(H.axP1,{'modeled','from EPMA'},'Location','best');
        padY(H.axP1);

        cla(H.axP3); hold(H.axP3,'on');
        expqP = P.C_Mg_plg_new ./ P.C_Mg_liq_eq_rim;        % = K_Mg; sigma_u = sigma_Mg / K
        hIniP3 = plot(H.axP3,pr.x,P.C_Mg_liq_initial,'-','LineWidth',1.6,'Color',col.dark);
        hEqP3  = plot(H.axP3,pr.x,P.C_Mg_liq_eq,'-','LineWidth',1.4,'Color',col.lightsea);
        hObsP3 = dataErrorbar(H.axP3,pr.x,P.C_Mg_liq_obs,effSigma(pr.MgSig,H.sigMg.Value)./expqP);
        xline(H.axP3,pr.x(P.rim_pos),'--','Color',col.red,'LineWidth',1.2,'Label','rim step');
        if bcComplete()          % second rim at the far end (rim-to-rim)
            xline(H.axP3,pr.x(numel(pr.x)-P.rim_pos+1),'--','Color',col.red,'LineWidth',1.2,'Label','rim step');
        end
        hold(H.axP3,'off');
        xlabel(H.axP3,'x (um)'); ylabel(H.axP3,'Fictive melt Mg (wt.%)');
        if P.customInit
            title(H.axP3,'Melt Mg (apparent, loaded profile with rim reset / final from data)');
            legend(H.axP3,[hObsP3 hIniP3 hEqP3],{'apparent (EPMA)','initial (loaded, rim reset)','eq. with rim'},'Location','best');
        else
            title(H.axP3,'Reconstructed melt Mg (set rim\_pos here)');
            legend(H.axP3,[hObsP3 hIniP3 hEqP3],{'apparent (EPMA)','initial step','eq. with rim'},'Location','best');
        end
        padY(H.axP3);

        cla(H.axP2); hold(H.axP2,'on');
        hIniP2 = plot(H.axP2,pr.x,P.C_Mg_plg_old,'-','LineWidth',1.6,'Color',col.dark);
        hEqP2  = plot(H.axP2,pr.x,P.C_Mg_plg_new,'-','LineWidth',1.6,'Color',col.lightsea);
        hObsP2 = dataErrorbar(H.axP2,pr.x,pr.Mg,effSigma(pr.MgSig,H.sigMg.Value));
        hold(H.axP2,'off');
        xlabel(H.axP2,'x (um)'); ylabel(H.axP2,'Mg_{pl} (wt%)');
        if P.customInit
            title(H.axP2,'Mg-in-plagioclase: loaded initial profile (rim reset) / final / EPMA');
            legend(H.axP2,[hIniP2 hEqP2 hObsP2],{'initial (loaded, rim reset)','final (eq.)','EPMA'},'Location','best');
        else
            title(H.axP2,'Mg-in-plagioclase: initial / final / EPMA');
            legend(H.axP2,[hIniP2 hEqP2 hObsP2],{'initial','final (eq.)','EPMA'},'Location','best');
        end
        padY(H.axP2);

        drawAnProfile(H.axPAn);
    end

    function hMk = dataErrorbar(ax,x,y,e)
        % Measured points with thin grey error bars. errorbar() draws bars and
        % markers as one object, so they are split: the bars go to the back of
        % the axes (behind the model curves), the markers are plotted last (on
        % top). Returns the marker handle for the legend.
        hBar = errorbar(ax,x,y,e,'LineStyle','none','Color',[0.6 0.6 0.6], ...
            'LineWidth',0.5,'CapSize',3);
        uistack(hBar,'bottom');
        hMk = plot(ax,x,y,'o','LineStyle','none','MarkerFaceColor',col.sun, ...
            'MarkerEdgeColor',col.dark,'MarkerSize',5);
    end

    function drawAnProfile(ax,stacked)
        if nargin < 2, stacked = false; end
        pr=D.profiles(D.cur);  An=curAn();
        cla(ax); hold(ax,'on');
        plot(ax,pr.x,pr.An_raw,'-o','LineWidth',1.0,'Color',col.sea, ...
             'MarkerFaceColor',col.navy,'MarkerEdgeColor',col.dark,'MarkerSize',5);
        plot(ax,pr.x,An,'-','LineWidth',1.4,'Color',col.dark);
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

    function drawDiffusion(P,o,cbest,t_all)
        pr=D.profiles(D.cur);
        % duration actually integrated (last stored step), not the control value,
        % so the label always matches the run that produced o. The integrator
        % overshoots the requested duration by up to one time step.
        tmaxYr = o.time_days(end)/365;
        % keep the best-fit profile available for "Save best-fit profile"
        Last.has=true;  Last.Mg=o.c_best;  Last.time_days=o.best_time_days;  Last.profIdx=D.cur;

        % set the linked x-range FIRST (limits are manual once axes are linked,
        % and auto y-limits only fit data inside the current x-window), with a
        % small buffer so thick lines are not clipped at the frame
        xr = [min(pr.x) max(pr.x)];  xpad = max(0.02*(xr(2)-xr(1)), 1);
        xlim(H.axD1,[xr(1)-xpad, xr(2)+xpad]);

        cla(H.axD1); hold(H.axD1,'on');
        % Every legend entry below is bound to an explicit handle. Passing only
        % labels makes MATLAB assign them in creation order, so the optional
        % Monte-Carlo band silently shifted every label by one as soon as a MC
        % run had populated cbest (initial -> the band, final -> the initial
        % line, EPMA -> the best-fit line, and the data markers unlabelled).
        hBand = gobjects(0);
        if ~isempty(cbest)                                  % 95% band (2.5-97.5 pct)
            lo=prctile(cbest,2.5,1)'; hi=prctile(cbest,97.5,1)';
            hBand = patch(H.axD1,[pr.x;flip(pr.x)],[lo;flip(hi)],[1 0.45 0.4],'FaceAlpha',0.22,'EdgeColor','none');
        end
        hInit = plot(H.axD1,pr.x,P.C_Mg_plg_old,'-','LineWidth',1.4,'Color',col.dark);
        hEq   = plot(H.axD1,pr.x,P.C_Mg_plg_new,'-','LineWidth',1.4,'Color',col.lightsea);
        % profile at the full duration entered by the user: shows how much
        % further the model would run past the best fit (drawn behind it)
        hTmax = plot(H.axD1,pr.x,o.c_final,'-','LineWidth',1.4,'Color',col.grey);
        hBest = plot(H.axD1,pr.x,o.c_best,'-','LineWidth',1.8,'Color',col.lightred);
        hData = dataErrorbar(H.axD1,pr.x,pr.Mg,effSigma(pr.MgSig,H.sigMg.Value));
        hold(H.axD1,'off');
        ylabel(H.axD1,'Mg_{pl} (wt%)');
        title(H.axD1,sprintf('Best-fit profile  (%.0f days)',o.best_time_days));
        lh = gobjects(1,5);  lh(1)=hInit; lh(2)=hEq; lh(3)=hTmax; lh(4)=hBest; lh(5)=hData;
        lb = {'initial','final (eq.)',sprintf('t_{max} = %.4g yr',tmaxYr),'best-fit','EPMA'};
        if ~isempty(hBand), lh(end+1)=hBand;  lb{end+1}='95% MC range';  end
        legend(H.axD1,lh,lb,'Location','best','FontSize',7);
        padY(H.axD1);
        H.axD1.XTickLabel = {};                 % stacked: ticks on bottom panel only

        % fictive-melt (apparent-melt) space: mirrors axD1 for u = C*e^{-q}
        expq = P.C_Mg_plg_new ./ P.C_Mg_liq_eq_rim;     % = exp(q), no T needed
        cla(H.axDu); hold(H.axDu,'on');
        hBandU = gobjects(0);                            % see the note on axD1
        if ~isempty(cbest)
            ub = cbest ./ expq.';                        % N x nodes
            hBandU = patch(H.axDu,[pr.x;flip(pr.x)],[prctile(ub,2.5,1)';flip(prctile(ub,97.5,1)')], ...
                  [1 0.45 0.4],'FaceAlpha',0.22,'EdgeColor','none');
        end
        hInitU = plot(H.axDu,pr.x,P.C_Mg_liq_initial,'-','LineWidth',1.4,'Color',col.dark);
        hEqU   = plot(H.axDu,pr.x,P.C_Mg_liq_eq,'-','LineWidth',1.4,'Color',col.lightsea);
        hTmaxU = plot(H.axDu,pr.x,o.c_final./expq,'-','LineWidth',1.4,'Color',col.grey);
        hBestU = plot(H.axDu,pr.x,o.c_best./expq,'-','LineWidth',1.8,'Color',col.lightred);
        % error bars mapped into fictive-melt space: sigma_u = sigma_Mg / K
        hDataU = dataErrorbar(H.axDu,pr.x,P.C_Mg_liq_obs,effSigma(pr.MgSig,H.sigMg.Value)./expq);
        hold(H.axDu,'off');
        xlabel(H.axDu,'x (um)'); ylabel(H.axDu,'Fictive melt Mg (wt.%)');
        lhU = gobjects(1,5);  lhU(1)=hInitU; lhU(2)=hEqU; lhU(3)=hTmaxU; lhU(4)=hBestU; lhU(5)=hDataU;
        lbU = {'initial','final (flat)',sprintf('t_{max} = %.4g yr',tmaxYr),'best-fit','EPMA app.'};
        if ~isempty(hBandU), lhU(end+1)=hBandU;  lbU{end+1}='95% MC range';  end
        legend(H.axDu,lhU,lbU,'Location','best','FontSize',7);
        padY(H.axDu);

        drawAnProfile(H.axDAn,true);            % stacked variant (no title/x labels)

        cla(H.axD2); hold(H.axD2,'on');
        plot(H.axD2,o.time_days/365,o.misfit,'-','LineWidth',1.5,'Color',col.dark);
        plot(H.axD2,o.best_time_days/365,o.best_score,'o','MarkerFaceColor',col.lightred,'MarkerEdgeColor',col.dark,'MarkerSize',7);
        hold(H.axD2,'off');
        xlabel(H.axD2,'Time (years)');
        if o.weighted, ylabel(H.axD2,'reduced chi^2'); else, ylabel(H.axD2,'RMSD misfit (wt%)'); end
        title(H.axD2,'Misfit vs time (reference run)');
        padY(H.axD2);

        cla(H.axD3); set(H.axD3,'XScale','linear');
        if ~isempty(t_all) && numel(t_all)>1
            tyr = t_all(:)/365;  tyr = tyr(isfinite(tyr) & tyr>0);     % days -> years, log needs >0
            if numel(tyr)>1 && max(tyr)>min(tyr)
                edges = logspace(log10(min(tyr)),log10(max(tyr)),21);  % log-spaced bins
                histogram(H.axD3,tyr,edges,'FaceColor',col.navy);
                set(H.axD3,'XScale','log');
                H.axD3.XTick = 10.^(floor(log10(min(tyr))):ceil(log10(max(tyr))));  % decade ticks (yr)
                H.axD3.XTickLabel = string(H.axD3.XTick);          % plain years (0.1,1,10,100,...)
            else
                histogram(H.axD3,tyr,'FaceColor',col.navy);
            end
            xlabel(H.axD3,'Best-fit time (years)'); ylabel(H.axD3,'# occurrences');
            title(H.axD3,sprintf('Timescale distribution (n=%d)',numel(tyr)));
        else
            title(H.axD3,'(run Full Monte Carlo)');
        end
        padY(H.axD3);
    end

    function clearDiffusion()
        for ax=[H.axD1 H.axDu H.axDAn H.axD2 H.axD3], cla(ax); title(ax,''); end
        title(H.axD1,'(run a fit for this profile)');
    end

% ===================== fitting =============================================
    function onPreview(~,~)
        if ~D.loaded, return; end
        saveControls(D.cur);
        pr=D.profiles(D.cur);  An=curAn();  T=H.Tmean.Value+273.15;  dur=H.dur.Value*365*24*3600;
        P=drawPartition();
        o=diffusion_core(An,pr.x,pr.Mg,P,T,R,dur,bcComplete(),H.upwind.Value,H.sigMg.Value,H.sigx.Value,bcCore(),H.Dmodel.Value,H.aSiO2.Value);
        drawDiffusion(P,o,[],[]);
        H.result.Text=sprintf('Preview: %.0f d (%.2f yr) | %s\n%s', ...
            o.best_time_days,o.best_time_days/365,fitText(o), ...
            dmodelText(H.Dmodel.Value,H.aSiO2.Value, ...
                       mg_diffusivity_check(H.Dmodel.Value,H.Tmean.Value,An,H.aSiO2.Value)));
        tg.SelectedTab=tabD;
    end

    function onFullMC(~,~)
        if ~D.loaded, return; end
        saveControls(D.cur);
        dlg=uiprogressdlg(fig,'Title','Monte Carlo','Message','Running...','Cancelable','on');
        runProfile(D.cur,true,dlg);
        close(dlg);
        writeCSVs();
        H.status.Text=sprintf('Profile %d (%s) done. CSVs updated.',D.cur,D.profiles(D.cur).name);
        tg.SelectedTab=tabD;
    end

    function onRunAll(~,~)
        if ~D.loaded, return; end
        saveControls(D.cur);
        cur_params=D.params(D.cur);
        dlg=uiprogressdlg(fig,'Title','Run all profiles','Message','...','Cancelable','on');
        done=0;
        for i=1:D.np
            if dlg.CancelRequested, break; end
            if ~D.visited(i), D.params(i)=cur_params; end   % apply current to untouched
            runProfile(i,false,[]); done=done+1;
            dlg.Value=i/D.np;  dlg.Message=sprintf('Profile %d of %d (%s)',i,D.np,D.profiles(i).name);
        end
        close(dlg);
        writeCSVs();
        gotoProfile(D.cur);                  % refresh display with stored result
        H.status.Text=sprintf('Ran %d profiles. CSVs written:\n%s\n%s',done,D.summaryCSV,D.rawCSV);
    end

    % ----- multi-episode workflow: use every fitted profile's best-fit curve
    % (at that profile's own stored parameters) as the step-2 initial condition,
    % leaving each profile's real EPMA data untouched as the fitting target ---
    function onUseAsInit(~,~)
        if ~D.loaded, return; end
        saveControls(D.cur);
        % referenceFit only needs D.params(i) (populated for every profile at
        % load time, and kept current by saveControls/navigation), so this
        % works regardless of whether a profile was ever fit with Quick
        % preview, Full Monte Carlo, Run ALL, or not fit at all yet.
        for i=1:D.np
            [~,oref]=referenceFit(i);
            D.profiles(i).customMg=oref.c_best;
            D.profiles(i).customMgLoaded=true;
        end
        H.useCustomInit.Enable='on';  H.useCustomInit.Value=true;
        H.customLbl.Text=sprintf('%d/%d profiles have a step-2 initial profile set',D.np,D.np);
        drawPartition();
        H.status.Text=sprintf(['Set the step-2 initial condition for all %d profiles from a quick fit at ' ...
            'each profile''s current parameters.\nAdjust the rim/melt parameters for the new episode, then ' ...
            'Quick preview, Full Monte Carlo, or Run ALL profiles -- fitting still targets each profile''s ' ...
            'real EPMA data.'],D.np);
    end

    % deterministic reference fit (mean T, no noise) for profile idx, at its
    % own stored parameters; shared by runProfile (chi2red/plots) and
    % onUseAsInit (the curve saved as the next episode's initial condition)
    function [Pref,oref] = referenceFit(idx)
        pr=D.profiles(idx); pp=D.params(idx);
        Tmu=pp.Tmean+273.15;  dur=pp.dur*365*24*3600;  pm=pp.model;  SiO2=pp.SiO2;  rim=pp.rim;
        opts=struct('dMg_rim',pp.dMgRim,'dMg_init',pp.dMgInit,'A_custom',pp.Acustom,'B_custom',pp.Bcustom, ...
                    'complete',pp.complete);
        An=smoothAn(pr.An_raw,pp.smooth);
        Pref=computeP(An,pr.x,pr.Mg,Tmu,pm,SiO2,rim,opts,pr.customMg,H.useCustomInit.Value);
        oref=diffusion_core(An,pr.x,pr.Mg,Pref,Tmu,R,dur,pp.complete,pp.upwind,pp.sigMg,pp.sigx,pp.coreBC,pp.Dmodel,pp.aSiO2);
    end

    % core per-profile Monte Carlo; stores results in D.results(idx)
    function runProfile(idx,doDraw,dlg)
        pr=D.profiles(idx); pp=D.params(idx);
        N=max(1,round(pp.N));  Tmu=pp.Tmean+273.15;  Tsig=pp.Tsig;  sigMg=pp.sigMg;
        dur=pp.dur*365*24*3600;  pm=pp.model;  SiO2=pp.SiO2;  rim=pp.rim;
        opts=struct('dMg_rim',pp.dMgRim,'dMg_init',pp.dMgInit,'A_custom',pp.Acustom,'B_custom',pp.Bcustom, ...
                    'complete',pp.complete);
        An=smoothAn(pr.An_raw,pp.smooth);          % per-profile An smoothing
        nodes=numel(pr.x);
        useCustom=H.useCustomInit.Value;           % same toggle for every MC sample of this profile
        seedUsed=startMC(pp.seed);                 % reseed: fixed, or a new recorded seed
        Td=Tmu+Tsig.*randn(N,1);
        t_all=zeros(N,1);  cbest=zeros(N,nodes);
        for k=1:N
            if ~isempty(dlg) && dlg.CancelRequested, t_all=t_all(1:max(k-1,1)); cbest=cbest(1:max(k-1,1),:); break; end
            Mg=pr.Mg+randn(nodes,1).*sigMg;
            P=computeP(An,pr.x,Mg,Td(k),pm,SiO2,rim,opts,pr.customMg,useCustom);
            o=diffusion_core(An,pr.x,Mg,P,Td(k),R,dur,pp.complete,pp.upwind,pp.sigMg,pp.sigx,pp.coreBC,pp.Dmodel,pp.aSiO2);
            t_all(k)=o.best_time_days;  cbest(k,:)=o.c_best(:)';
            if ~isempty(dlg) && (mod(k,25)==0 || k==N)
                dlg.Value=k/N;  dlg.Message=sprintf('Sample %d of %d',k,N);
            end
        end
        % representative deterministic fit (mean T, no noise) for chi2red / plots
        [Pref,oref]=referenceFit(idx);
        % t_mean/t_std are the plain (linear-space) mean/std, kept only for
        % backward CSV compatibility -- they are a poor summary of the
        % right-skewed MC timescale distribution (the arithmetic mean is
        % pulled up by the long tail, and "mean +/- std" is not a meaningful
        % range for data that can't go below zero). t_median and t_geomean
        % coincide for a well-behaved lognormal sample (a useful diagnostic:
        % if they diverge a lot, the MC output isn't very lognormal-shaped).
        % t_gsd (geometric/multiplicative SD) is the log-normal-appropriate
        % spread: the ~68% range is [t_median/t_gsd, t_median*t_gsd].
        tl=log(t_all);
        s=struct('profile',pr.num,'name',pr.name,'model',pm,'SiO2',SiO2, ...
                 'Tmean',pp.Tmean,'Tsig',Tsig,'sigMg',sigMg,'sigx',pp.sigx,'rim',rim,'smooth',pp.smooth,'complete',pp.complete,'coreBC',pp.coreBC,'upwind',pp.upwind, ...
                 'Dmodel',pp.Dmodel,'aSiO2',pp.aSiO2, ...
                 'dMgRim',pp.dMgRim,'dMgInit',pp.dMgInit,'Acustom',pp.Acustom,'Bcustom',pp.Bcustom, ...
                 'N',numel(t_all),'dur',pp.dur, ...
                 't_median',median(t_all),'t_mean',mean(t_all),'t_std',std(t_all), ...
                 't_geomean',exp(mean(tl)),'t_gsd',exp(std(tl)), ...
                 't_p2_5',prctile(t_all,2.5),'t_p97_5',prctile(t_all,97.5), ...
                 'chi2red',oref.best_chi2red,'rmsd',oref.best_rmsd,'bc_influence',oref.bc_influence, ...
                 'Dnote',mg_diffusivity_check(pp.Dmodel,pp.Tmean,An,pp.aSiO2), ...
                 'seed',seedUsed);
        D.results(idx).has=true;  D.results(idx).name=pr.name;
        D.results(idx).t_all=t_all;  D.results(idx).cbest=cbest;  D.results(idx).summary=s;
        if doDraw
            drawPartition();                 % refresh partition tab (current profile)
            drawDiffusion(Pref,oref,cbest,t_all);
            H.result.Text=resultText(s);
        end
    end

    % Seeds the global stream for one Monte Carlo run and returns the seed, so
    % every run can be reproduced: a blank seed draws a new one from the
    % private seedStream, a number is used as given.
    function seedUsed = startMC(seed)
        if isempty(seed) || ~isfinite(seed)
            seedUsed = randi(seedStream, 2^31-1);
        else
            seedUsed = round(abs(seed));
        end
        rng(seedUsed,'twister');
    end

% ===================== CSV output =========================================
    function writeCSVs()
        idx=find([D.results.has]);
        if isempty(idx), return; end
        % --- summary (one row per profile) ---
        hdr={'profile','name','part_model','SiO2_wt','T_mean_C','T_sigma_K', ...
             'sigma_Mg_wt','sigma_x_um','rim_pos','An_smooth','complete_BC','core_BC','upwind','dMg_rim_wt','dMg_init_wt','A_custom','B_custom', ...
             'N','duration_yr','t_median_d','t_mean_d','t_std_d','t_geomean_d','t_p2.5_d','t_p97.5_d','chi2red','t_gsd','bc_influence', ...
             'D_model','aSiO2','seed'};
        S=cell(numel(idx),numel(hdr));
        for r=1:numel(idx)
            s=D.results(idx(r)).summary;
            S(r,:)={s.profile,s.name,s.model,s.SiO2,s.Tmean,s.Tsig,s.sigMg,s.sigx,s.rim,s.smooth,s.complete,s.coreBC,s.upwind, ...
                    s.dMgRim,s.dMgInit,s.Acustom,s.Bcustom,s.N,s.dur, ...
                    s.t_median,s.t_mean,s.t_std,s.t_geomean,s.t_p2_5,s.t_p97_5,s.chi2red,s.t_gsd,s.bc_influence, ...
                    s.Dmodel,s.aSiO2,s.seed};
        end
        try
            writecell([hdr;S],D.summaryCSV);
        catch err
            H.status.Text=sprintf('Summary CSV write failed (open in Excel?): %s',err.message);
        end
        % --- raw timescales (columns = profile names) ---
        names={D.results(idx).name};
        tcols={D.results(idx).t_all};
        maxN=max(cellfun(@numel,tcols));
        M=nan(maxN,numel(idx));
        for c=1:numel(idx), v=tcols{c}; M(1:numel(v),c)=v(:); end
        C2=[names; num2cell(M)];
        nanmask=cellfun(@(v) isnumeric(v)&&isscalar(v)&&isnan(v),C2);
        C2(nanmask)={''};
        try
            writecell(C2,D.rawCSV);
        catch err
            H.status.Text=sprintf('Timescales CSV write failed (open in Excel?): %s',err.message);
        end
    end

% ===================== figure export ======================================
    function onExport(~,~)
        if ~D.loaded
            H.status.Text='Load a dataset first.';
            return;
        end
        % PDFs go next to the input dataset, named by dataset + current profile
        [fdir,fbase]=fileparts(D.file);
        pname=matlab.lang.makeValidName(D.profiles(D.cur).name);   % filename-safe
        fP=fullfile(fdir,sprintf('%s_%s_partitioning.pdf',fbase,pname));
        fD=fullfile(fdir,sprintf('%s_%s_diffusion.pdf',fbase,pname));
        try
            exportgraphics(H.tlP,fP);
            exportgraphics(H.tlD,fD);
            H.status.Text=sprintf('Saved:\n%s\n%s',fP,fD);
        catch err
            H.status.Text=sprintf('PDF export failed (file open in a viewer?): %s',err.message);
        end
    end

    % ----- save the best-fit profile as a new An/x/Mg_epma profile ---------
    % (loadable back into any of these GUIs, e.g. to continue diffusion
    % modeling from this profile in a new episode with a new rim melt value)
    function onSaveProfile(~,~)
        if ~Last.has
            H.status.Text='Run a fit for this profile first.';
            return;
        end
        pr=D.profiles(Last.profIdx);
        pname=matlab.lang.makeValidName(pr.name);
        [fdir,~]=fileparts(D.file);
        folder=uigetdir(fdir,sprintf(['Select or create a folder to save %s ' ...
            'best-fit profile (%.0f d) as An.mat, x.mat, Mg_epma.mat'],pname,Last.time_days));
        if isequal(folder,0), return; end
        try
            saveProfileMat(folder, pr.An_raw, pr.x, Last.Mg);
            H.status.Text=sprintf('Saved %s best-fit profile (%.0f d) to:\n%s',pname,Last.time_days,folder);
        catch err
            H.status.Text=sprintf('Save failed: %s',err.message);
        end
    end

% ===================== small helpers ======================================
    % wraps compute_partitioning, then (if useCustom and customMg is non-empty)
    % overwrites the initial condition with customMg -- the outer rim_pos nodes
    % (both ends if opts.complete) are re-equilibrated to the CURRENT rim melt
    % (P.C_Mg_plg_new), while the rest of customMg is kept as the interior
    % starting shape carried over from the previous episode. Mirrors computeP
    % in laplage_diffusion_gui.m; Mg (the fitting target) is untouched either way.
    function P = computeP(An,x,Mg,T,pm,SiO2,rim,opts,customMg,useCustom)
        P = compute_partitioning(An,x,Mg,T,pm,SiO2,R,rim,opts);
        useCustom = useCustom && ~isempty(customMg);
        if useCustom
            n = numel(x);
            expq = P.C_Mg_plg_new ./ P.C_Mg_liq_eq_rim;
            Cold = customMg(:);
            if opts.complete
                rp = max(1, min(round(rim), floor((n-1)/2)));
                Cold(1:rp)       = P.C_Mg_plg_new(1:rp);
                Cold(n-rp+1:end) = P.C_Mg_plg_new(n-rp+1:end);
            else
                rp = max(1, min(round(rim), n-1));
                Cold(1:rp) = P.C_Mg_plg_new(1:rp);
            end
            P.C_Mg_plg_old     = Cold;
            P.C_Mg_liq_initial = Cold ./ expq;
            P.rim_pos          = rp;
        end
        P.customInit = useCustom;
    end

    function opts=getOpts()
        opts=struct('dMg_rim',H.dMgRim.Value,'dMg_init',H.dMgInit.Value, ...
                    'A_custom',H.Acustom.Value,'B_custom',H.Bcustom.Value, ...
                    'complete',bcComplete());
    end

    % --- boundary-condition dropdown accessors -----------------------------
    % The single H.bc control encodes the two arguments the solver expects:
    % bothRim (logical) and coreBC (char). Kept separate so saved parameter
    % sets and CSVs stay backwards compatible with the old complete_BC flag.
    function tf=bcComplete()
        tf = strcmp(H.bc.Value,'rimrim');
    end
    function s=bcCore()
        if strcmp(H.bc.Value,'fixed'), s='fixed'; else, s='noflux'; end
    end
    function A=curAn()                                   % current profile An at the control smoothing
        A=smoothAn(D.profiles(D.cur).An_raw, H.smooth.Value);
    end
    function updateCustomEnable()
        s=matlab.lang.OnOffSwitchState(H.model.Value==3);
        H.Acustom.Enable=s;  H.Bcustom.Enable=s;
        H.aSiO2.Enable=matlab.lang.OnOffSwitchState(~strcmp(H.Dmodel.Value,'vanorman2014'));
    end
    function txt=resultText(s)
        % median + geometric SD range, not plain mean+-std, which is a poor
        % summary of the right-skewed MC timescale distribution (see the
        % note in runProfile).
        txt=sprintf('MC (n=%d): median %.0f d (%.2f yr), ~68%% range %.0f-%.0f d (GSD=%.2f) | chi2_red=%.2f, RMSD %.4f', ...
                    s.N,s.t_median,s.t_median/365,s.t_median/s.t_gsd,s.t_median*s.t_gsd,s.t_gsd,s.chi2red,s.rmsd);
        if isfield(s,'seed'), txt=sprintf('%s | seed %d',txt,s.seed); end
        % Interior-boundary influence: how far the last node drifted by the
        % best-fit time, as a fraction of the initial profile range. Above a
        % couple of percent the timescale depends on the interior BC, so the
        % run is worth repeating with the other core option and reporting both.
        if isfield(s,'bc_influence') && ~isnan(s.bc_influence)
            if s.bc_influence > 0.02
                txt=sprintf('%s\nInterior BC influence %.1f%% -- front reached the profile end; compare core BC options.', ...
                            txt,100*s.bc_influence);
            else
                txt=sprintf('%s | interior BC influence %.1f%%',txt,100*s.bc_influence);
            end
        end
        if isfield(s,'Dmodel')
            txt=sprintf('%s\n%s',txt,dmodelText(s.Dmodel,s.aSiO2,s.Dnote));
        end
    end
    % one-line description of the diffusivity used, plus any range warning
    function txt=dmodelText(key,a,note)
        txt=['D_Mg: ' DMODEL_ITEMS{strcmp(DMODEL_KEYS,key)}];
        if ~strcmp(key,'vanorman2014'), txt=sprintf('%s, aSiO2 = %.2f',txt,a); end
        if ~isempty(note), txt=sprintf('%s\n%s',txt,note); end
    end
    function setRunEnabled(tf)
        s=matlab.lang.OnOffSwitchState(tf);
        H.prevNav.Enable=s; H.nextNav.Enable=s; H.jump.Enable=s;
        H.previewBtn.Enable=s; H.mcBtn.Enable=s; H.runAllBtn.Enable=s;
        H.exportBtn.Enable=s; H.saveBtn.Enable=s; H.useInitBtn.Enable=s;
        H.model.Enable=s; H.rim.Enable=s; H.rimEdit.Enable=s;
    end
end

% ============ module-level UI builders ====================================
function addLabel(parent,row,coln,txt)
    l=uilabel(parent,'Text',txt);  l.Layout.Row=row;  l.Layout.Column=coln;
end
function f=addNum(parent,row,txt,val,cb)
    addLabel(parent,row,1,txt);
    f=uieditfield(parent,'numeric','Value',val);
    f.Layout.Row=row;  f.Layout.Column=2;
    if ~isempty(cb), f.ValueChangedFcn=cb; end
end

function A=smoothAn(Araw,w)
% Gaussian smoothing of the An profile; window w<=1 returns the raw data.
    w=round(w);
    if w<=1, A=Araw(:); else, A=smoothdata(Araw(:),'gaussian',w); end
end

function s=normCoreBC(v)
% Coerces a readtable cell value to a valid coreBC string. Anything not
% recognised as 'fixed' falls back to the default no-flux interior.
    if iscell(v), v = v{1}; end
    s = char(lower(strtrim(string(v))));
    if ~strcmp(s,'fixed'), s = 'noflux'; end
end

function s=normDmodel(v,keys)
% Coerces a readtable cell value to a valid diffusivity-model key; anything
% unrecognised falls back to the default Van Orman et al. (2014).
    if iscell(v), v = v{1}; end
    s = char(lower(strtrim(string(v))));
    if ~any(strcmp(s,keys)), s = 'vanorman2014'; end
end

function tf=toLogical(v)
% Coerces a single readtable cell value to logical, tolerating the encodings
% either codebase (or a hand-edited CSV) may use: MATLAB's writecell writes
% logicals as 0/1; the Python port's csv.writer writes "True"/"False".
    if iscell(v), v = v{1}; end
    if islogical(v), tf = v; return; end
    if isnumeric(v), tf = v ~= 0; return; end
    s = lower(strtrim(string(v)));
    tf = any(s == ["true","1","yes"]);
end

function e=effSigma(MgSig,globalSig)
% Per-node Mg error bar: the per-spot value (from an optional 6th
% spreadsheet column) where given, falling back to the single global Mg
% sigma control wherever that per-spot value is missing (NaN). Display
% only -- does not affect the fit, which still uses the scalar sigma_c.
    e=MgSig(:);
    e(isnan(e))=globalSig;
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

function txt=fitText(o)
% Goodness-of-fit summary string for the result label.
    if o.weighted
        txt=sprintf('chi2_red=%.2f, RMSD %.4f wt%%', o.best_chi2red, o.best_rmsd);
    else
        txt=sprintf('RMSD %.4f wt%%', o.best_rmsd);
    end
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
