function laplage_launcher
%LAPLAGE_LAUNCHER  Small start window that opens either LAPLAGE GUI.
%   This is the entry point of the standalone (compiled) build, so that one
%   application gives access to both the batch-fitting and the forward-model
%   GUIs. It can also be run from MATLAB.
%
%   See also LAPLAGE_DIFFUSION_GUI_BATCH, LAPLAGE_DIFFUSION_GUI_FORWARD, BUILD_STANDALONE.

APP_NAME = laplage_appname();
fig = uifigure('Name',APP_NAME,'Position',[200 300 360 190],'Resize','off');
g = uigridlayout(fig,[3 1],'RowHeight',{'1x',40,40},'Padding',[20 16 20 20],'RowSpacing',10);

uilabel(g,'Text',sprintf('%s\nMg diffusion in plagioclase',APP_NAME), ...
    'HorizontalAlignment','center','FontWeight','bold','FontSize',14);
uibutton(g,'Text','Batch fitting (data + Monte Carlo)', ...
    'ButtonPushedFcn',@(~,~) laplage_diffusion_gui_batch);
uibutton(g,'Text','Forward model', ...
    'ButtonPushedFcn',@(~,~) laplage_diffusion_gui_forward);

% In a compiled build, keep the process alive until this window is closed.
% Each GUI also waits on its own window, so GUIs opened from here stay open
% even if this window is closed first.
if isdeployed, uiwait(fig); end
end
