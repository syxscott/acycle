function window = multivariateGUI(context,method,dataMatrix,axisValues,seriesNames,baseName,source)
%MULTIVARIATEGUI Acycle's distance-based multivariate analysis window.
%   PCoA runs on opening. The group tests wait for explicit boundaries.

if nargin < 4
    error('Acycle:Multivariate:MissingData','Supply samples and their depth/time coordinates.');
end
validateattributes(dataMatrix,{'numeric'},{'2d','real','finite','nonempty'});
validateattributes(axisValues,{'numeric'},{'vector','real','finite','numel',size(dataMatrix,1)});
if nargin < 5 || isempty(seriesNames)
    seriesNames = cellstr(compose("Variable %d",1:size(dataMatrix,2)));
end
if nargin < 6 || isempty(baseName)
    baseName = 'data';
end
if nargin < 7 || isempty(source)
    source = struct('directory',ac_working_directory('get',pwd),'files',{{}}, ...
        'inputRows',size(dataMatrix,1),'excludedRows',0);
end
if isempty(method) || strcmpi(method,'ordination')
    method = 'pcoa';
end
method = validatestring(method,{'pcoa','anosim','permanova'});
chinese = isfield(context,'lang_choice') && context.lang_choice == 1;
settings = ac_user_settings('load');

S = struct();
S.ctx = context;
S.dataMatrix = double(dataMatrix);
S.axisValues = double(axisValues(:));
S.seriesNames = cellstr(string(seriesNames(:)).');
S.baseName = char(baseName);
S.source = source;
S.unit = '';
if isfield(context,'unit') && ~strcmpi(context.unit,'unit')
    S.unit = char(context.unit);
end
S.method = method;
S.run = struct();
S.busy = false;
S.progress = [];
S.zscore = true;
S.lastError = '';
S.lastSavedDirectory = '';
showWindow = strcmpi(get(groot,'DefaultFigureVisible'),'on');

S.UIFigure = uifigure('Name',tr('Acycle - Multivariate Analysis','Acycle - 多变量分析'), ...
    'Tag','multivariateGUI','Visible','off','Position',windowPosition(), ...
    'Color',[0.94 0.94 0.94],'Resize','on','CloseRequestFcn',@onClose);
window = S.UIFigure;
try
    buildUI();
    updateGroupPreview();
    if strcmp(S.method,'pcoa')
        S.LStatus.Text = tr('Ready.','就绪。');
    else
        S.LStatus.Text = tr('Enter group boundaries, then select Run.','填写分组分界后，点击运行。');
    end
    publish();
catch problem
    delete(window);
    rethrow(problem);
end
if showWindow
    window.Visible = 'on';
end
if strcmp(S.method,'pcoa')
    onRun([],[]);
end

    function buildUI()
        outer = uigridlayout(S.UIFigure,[2 2]);
        outer.RowHeight = {'1x',64};
        outer.ColumnWidth = {302,'1x'};
        outer.Padding = [12 12 12 10];

        controls = uigridlayout(outer,[12 2]);
        controls.Layout.Row = 1;
        controls.Layout.Column = 1;
        controls.ColumnWidth = {103,'1x'};
        controls.RowHeight = {27,51,27,26,27,28,39,27,28,27,27,70};
        controls.Padding = [5 6 5 6];
        controls.RowSpacing = 5;
        controls.Scrollable = 'on';

        label(controls,1,1,tr('Method','方法'));
        S.DMethod = uidropdown(controls,'Items',{tr('PCoA','主坐标分析 (PCoA)'), ...
            'ANOSIM','PERMANOVA'},'ItemsData',{'pcoa','anosim','permanova'}, ...
            'Value',S.method,'ValueChangedFcn',@onSettings);
        place(S.DMethod,1,2);

        summary = sprintf(tr('%d samples · %d variables · %d excluded rows', ...
            '%d 个样本 · %d 个变量 · 剔除 %d 行'),size(S.dataMatrix,1), ...
            size(S.dataMatrix,2),S.source.excludedRows);
        selected = label(controls,2,[1 2],summary);
        selected.WordWrap = 'on';
        selected.Tooltip = strjoin(S.seriesNames,newline);
        selected.FontWeight = 'bold';

        label(controls,3,1,tr('Distance','距离'));
        S.DMetric = uidropdown(controls,'Items',{'Euclidean','Manhattan','Bray-Curtis', ...
            tr('Jaccard (binary)','Jaccard（二元）')}, ...
            'ItemsData',{'euclidean','manhattan','braycurtis','jaccard'}, ...
            'Value','euclidean','ValueChangedFcn',@onSettings);
        place(S.DMetric,3,2);
        S.CStandardize = uicheckbox(controls,'Text',tr('Standardize variables (z-score)','变量标准化（z-score）'), ...
            'Value',true,'ValueChangedFcn',@onStandardize);
        place(S.CStandardize,4,[1 2]);

        label(controls,5,1,tr('Group boundaries','分组分界'));
        S.EBoundaries = uieditfield(controls,'text','Placeholder',tr('e.g. 25 40','例如 25 40'), ...
            'ValueChangedFcn',@onSettings);
        place(S.EBoundaries,5,2);
        S.LGroupHint = label(controls,6,[1 2],'');
        S.LGroupHint.WordWrap = 'on';
        S.LGroupInfo = label(controls,7,[1 2],'');
        S.LGroupInfo.WordWrap = 'on';

        label(controls,8,1,tr('PCoA correction','排序校正'));
        S.DCorrection = uidropdown(controls,'Items', ...
            {tr('Uncorrected','无校正'),'Lingoes'},'ItemsData',{'cmdscale','lingoes'}, ...
            'Value','cmdscale','ValueChangedFcn',@onSettings);
        place(S.DCorrection,8,2);

        S.CPermute = uicheckbox(controls,'Text',tr('Exploratory permutation p-value','计算探索性置换 p 值'), ...
            'Value',false,'ValueChangedFcn',@onSettings);
        place(S.CPermute,9,[1 2]);
        label(controls,10,1,tr('Permutations','置换次数'));
        S.EPermutations = uieditfield(controls,'numeric','Value',999,'Limits',[1 100000], ...
            'ValueChangedFcn',@onSettings);
        place(S.EPermutations,10,2);
        label(controls,11,1,tr('Random seed','随机种子'));
        S.ESeed = uieditfield(controls,'text','Placeholder',tr('Auto if blank','留空自动生成'), ...
            'ValueChangedFcn',@onSettings);
        place(S.ESeed,11,2);
        S.LDesign = label(controls,12,[1 2],'');
        S.LDesign.WordWrap = 'on';

        results = uigridlayout(outer,[2 2]);
        results.Layout.Row = 1;
        results.Layout.Column = 2;
        results.RowHeight = {'2x','1x'};
        results.Padding = [4 3 4 3];
        S.AxOrdination = uiaxes(results);
        place(S.AxOrdination,1,1);
        S.AxSecondary = uiaxes(results);
        place(S.AxSecondary,1,2);
        S.TReport = uitextarea(results,'Editable','off');
        place(S.TReport,2,[1 2]);

        actions = uigridlayout(outer,[2 4]);
        actions.Layout.Row = 2;
        actions.Layout.Column = [1 2];
        actions.RowHeight = {'1x',28};
        actions.RowSpacing = 3;
        actions.ColumnWidth = {'1x',92,112,112};
        actions.Padding = [5 0 5 0];
        S.LStatus = label(actions,1,[1 4],'');
        S.LStatus.WordWrap = 'on';
        S.BRun = uibutton(actions,'Text',tr('Run','运行'),'ButtonPushedFcn',@onRun, ...
            'FontWeight','bold','BackgroundColor',[0.11 0.02 0.97],'FontColor','white');
        place(S.BRun,2,2);
        S.BSaveData = uibutton(actions,'Text',tr('Save results','保存结果'),'ButtonPushedFcn',@onSave);
        place(S.BSaveData,2,3);
        S.BSaveAs = uibutton(actions,'Text',tr('Save as…','另存结果…'),'ButtonPushedFcn',@onSaveAs);
        place(S.BSaveAs,2,4);

        set(findall(S.UIFigure,'-property','FontSize'),'FontSize',settings.fontSize);
        title(S.AxOrdination,tr('Principal coordinates','主坐标'));
        title(S.AxSecondary,tr('Analysis summary','分析摘要'));
    end


    function onSettings(~,~)
        if S.busy
            return
        end
        S.method = S.DMethod.Value;
        if ~isempty(fieldnames(S.run))
            S.run = struct();
            clearResult();
        end
        S.lastError = '';
        S.LStatus.Text = tr('Settings changed. Select Run.','设置已更新，请点击运行。');
        updateGroupPreview();
        publish();
    end


    function onStandardize(~,~)
        S.zscore = S.CStandardize.Value;
        onSettings([],[]);
    end


    function updateGroupPreview()
        text = strtrim(S.EBoundaries.Value);
        if isempty(text)
            S.LGroupInfo.Text = '';
            S.LGroupInfo.Tooltip = '';
            return
        end
        try
            [~,names,counts] = multivariateGroupLabels(S.axisValues,text);
            info = char(strjoin(compose("%s=%d",string(names(:)),counts),', '));
            S.LGroupInfo.Text = info;
            S.LGroupInfo.Tooltip = info;
        catch problem
            S.LGroupInfo.Text = tr('Check the group boundaries.','请检查分组分界。');
            S.LGroupInfo.Tooltip = problem.message;
        end
    end


    function publish()
        standardizationAllowed = canStandardize(S.DMetric.Value);
        groupTest = ~strcmp(S.DMethod.Value,'pcoa');
        editable = ~S.busy;
        controls = {S.DMethod,S.DMetric,S.EBoundaries,S.DCorrection,S.BRun};
        for k = 1:numel(controls)
            controls{k}.Enable = editable;
        end
        S.CStandardize.Enable = editable && standardizationAllowed;
        S.CStandardize.Value = standardizationAllowed && S.zscore;
        S.CPermute.Enable = editable && groupTest;
        S.EPermutations.Enable = editable && groupTest && S.CPermute.Value;
        S.ESeed.Enable = S.EPermutations.Enable;
        canSave = editable && ~isempty(fieldnames(S.run));
        S.BSaveData.Enable = canSave;
        S.BSaveAs.Enable = canSave;
        if groupTest
            S.LGroupHint.Text = tr('A boundary belongs to the higher interval.', ...
                '分界值归入坐标值较高的区间。');
            S.LDesign.Text = tr('Depth/time samples may be autocorrelated. Free shuffles are exploratory here.', ...
                '相邻层位可能自相关。此处自由置换的 p 值仅供探索。');
        else
            S.LGroupHint.Text = tr('Optional. Only used to color the PCoA.', ...
                '可选，仅用于给主坐标图着色。');
            S.LDesign.Text = '';
        end
        setappdata(S.UIFigure,'MULTIVARIATE_STATE',S);
    end


    function onRun(~,~)
        if S.busy
            return
        end
        S.method = S.DMethod.Value;
        S.busy = true;
        S.run = struct();
        S.lastError = '';
        S.LStatus.Text = tr('Preparing analysis…','正在准备分析…');
        clearResult();
        cleanup = onCleanup(@finishWork); %#ok<NASGU>
        publish();
        try
            [inputs,groups,names,counts] = readInputs();
            if showWindow
                S.progress = uiprogressdlg(S.UIFigure,'Title', ...
                    tr('Multivariate Analysis','多变量分析'),'Cancelable','on');
            end
            distanceMessage = tr('Computing pairwise distances…','正在计算样本间距离…');
            D = multivariateDistanceMatrix(S.dataMatrix,inputs.metric,inputs.standardize, ...
                @(fraction)updateProgress(distanceMessage,0.6*fraction));

            if strcmp(S.method,'pcoa')
                statistics = [];
            else
                permutationMessage = tr('Computing group statistics…','正在计算分组统计量…');
                updateProgress(permutationMessage,0.6);
                args = {'Permutations',inputs.permutations,'RandomSeed',inputs.seed, ...
                    'ProgressFcn',@(fraction)updateProgress(permutationMessage,0.6+0.23*fraction)};
                if strcmp(S.method,'anosim')
                    statistics = multivariateAnosim(D,groups,args{:});
                else
                    statistics = multivariatePermanova(D,groups,args{:});
                end
            end
            ordinationMessage = tr('Computing principal coordinates…','正在计算主坐标…');
            updateProgress(ordinationMessage,0.85);
            ordination = multivariatePcoa(D,'Correction',inputs.correction);
            updateProgress(tr('Drawing results…','正在绘制结果…'),0.97);
            if isempty(statistics)
                statistics = ordination;
            end
            run = struct('method',S.method,'inputs',inputs,'groups',groups, ...
                'groupNames',{names},'groupCounts',counts,'distanceMatrix',D, ...
                'result',statistics,'ordinateResult',ordination);
            run.report = buildReport(run);
            drawResults(S.AxOrdination,S.AxSecondary,run);
            S.TReport.Value = splitlines(string(run.report));
            S.run = run;
            S.LStatus.Text = tr('Analysis complete.','分析完成。');
        catch problem
            if strcmp(problem.identifier,'Acycle:Multivariate:Cancelled')
                S.LStatus.Text = tr('Analysis cancelled.','已取消分析。');
            else
                S.lastError = problem.identifier;
                S.TReport.Value = splitlines(string(problem.message));
                S.LStatus.Text = tr('Analysis failed. See details in the report pane.', ...
                    '分析未完成，请查看结果区的提示。');
            end
        end
    end


    function [inputs,groups,names,counts] = readInputs()
        n = size(S.dataMatrix,1);
        if n > 3000
            error('Acycle:Multivariate:SampleLimit','%s',sprintf(tr( ...
                'Selected data have %d samples. This window supports at most 3000. Select a shorter interval or resample first.', ...
                '当前有 %d 个样本。此窗口最多支持 3000 个。请缩小分析区间或先重采样。'),n));
        end
        inputs = struct('metric',S.DMetric.Value,'standardize',S.CStandardize.Value, ...
            'boundaries',strtrim(S.EBoundaries.Value),'correction',S.DCorrection.Value, ...
            'permutations',0,'seed',[],'permutationDesign','None (descriptive)');
        [groups,names,counts] = multivariateGroupLabels(S.axisValues,inputs.boundaries);
        if strcmp(S.method,'pcoa')
            if isempty(inputs.boundaries)
                groups = [];
            end
            return
        end
        if nnz(counts) < 2
            error('Acycle:Multivariate:NeedTwoGroups','%s',tr( ...
                'Enter boundaries that place the data into at least two nonempty groups.', ...
                '请输入分界，使数据落入至少两个非空组。'));
        end
        if S.CPermute.Value
            inputs.permutations = S.EPermutations.Value;
            validateattributes(inputs.permutations,{'numeric'}, ...
                {'scalar','finite','integer','>=',1,'<=',100000});
            maxPermutations = floor(2.5e8/(n*(n-1)/2));
            if inputs.permutations > maxPermutations
                error('Acycle:Multivariate:PermutationLimit','%s',sprintf(tr( ...
                    'For %d samples, use at most %d permutations in the window.', ...
                    '%d 个样本在此窗口中最多可运行 %d 次置换。'),n,maxPermutations));
            end
            seedText = strtrim(S.ESeed.Value);
            if ~isempty(seedText)
                inputs.seed = str2double(seedText);
                validateattributes(inputs.seed,{'numeric'}, ...
                    {'real','scalar','finite','integer','>=',0,'<=',2^32-1});
            end
            inputs.permutationDesign = 'Free label permutation (exploratory for ordered samples)';
        end
    end


    function updateProgress(message,fraction)
        if ~isempty(S.progress) && isvalid(S.progress)
            S.progress.Message = message;
            S.progress.Value = fraction;
            drawnow limitrate
            if S.progress.CancelRequested
                error('Acycle:Multivariate:Cancelled','Multivariate analysis cancelled.');
            end
        end
    end


    function finishWork()
        if ~isempty(S.progress) && isvalid(S.progress)
            close(S.progress);
        end
        S.progress = [];
        S.busy = false;
        if isgraphics(S.UIFigure)
            publish();
        end
    end


    function clearResult()
        cla(S.AxOrdination,'reset');
        cla(S.AxSecondary,'reset');
        S.TReport.Value = '';
    end


    function onSaveAs(~,~)
        if S.busy || isempty(fieldnames(S.run))
            return
        end
        initialDirectory = S.source.directory;
        if ~isfolder(initialDirectory)
            initialDirectory = pwd;
        end
        directory = uigetdir(initialDirectory,tr('Choose a results folder','选择结果保存位置'));
        if ~isequal(directory,0)
            onSave([],[],directory);
        end
    end


    function onSave(~,~,directory)
        if S.busy || isempty(fieldnames(S.run))
            return
        end
        if nargin < 3
            directory = S.source.directory;
        end
        S.busy = true;
        S.lastError = '';
        S.lastSavedDirectory = '';
        S.LStatus.Text = tr('Saving results…','正在保存结果…');
        cleanup = onCleanup(@finishWork); %#ok<NASGU>
        publish();
        try
            figureHandle = figure('Visible','off','Color','white','Position',[100 100 1000 410], ...
                'Name',S.UIFigure.Name,'NumberTitle','off');
            closeFigure = onCleanup(@()delete(figureHandle)); %#ok<NASGU>
            tiles = tiledlayout(figureHandle,1,2,'TileSpacing','compact','Padding','compact');
            ordinationAxes = nexttile(tiles,1);
            secondaryAxes = nexttile(tiles,2);
            drawResults(ordinationAxes,secondaryAxes,S.run);
            [S.lastSavedDirectory,workbookSaved] = multivariateSave(S.run,S.source,S.baseName, ...
                S.axisValues,S.seriesNames,S.unit,figureHandle,directory);
            if workbookSaved
                S.LStatus.Text = sprintf(tr('Saved to %s','结果已保存至 %s'),S.lastSavedDirectory);
            else
                S.LStatus.Text = sprintf(tr('Saved to %s (parameters in CSV).', ...
                    '结果已保存至 %s，参数表为 CSV。'),S.lastSavedDirectory);
            end
            S.LStatus.Tooltip = S.lastSavedDirectory;
            if isfield(S.ctx,'listbox_acmain') && isgraphics(S.ctx.listbox_acmain) && ...
                    strcmp(ac_working_directory('get',pwd),directory)
                ac_refresh_main_list(S.ctx.listbox_acmain,directory);
            end
        catch problem
            S.lastError = problem.identifier;
            S.LStatus.Text = tr('Saving failed. See the report or choose Save as.', ...
                '保存失败。请查看报告，或选择另存结果。');
            S.TReport.Value = splitlines(string([S.run.report,newline,newline,problem.message]));
        end
    end


    function onClose(~,~)
        if S.busy
            S.LStatus.Text = tr('Wait for the current operation or cancel it first.', ...
                '请等待当前操作结束，或先取消计算。');
        else
            delete(S.UIFigure);
        end
    end


    function report = buildReport(run)
        ord = run.ordinateResult;
        linesText = {upper(run.method); sprintf(tr('%d samples · %d variables · %d excluded rows', ...
            '%d 个样本 · %d 个变量 · 剔除 %d 行'),size(S.dataMatrix,1),size(S.dataMatrix,2),S.source.excludedRows); ...
            sprintf(tr('Distance %s | z-score %d | ordination correction %s', ...
                '距离 %s | z-score %d | 排序校正 %s'),run.inputs.metric,run.inputs.standardize,ord.correction); ...
            sprintf(tr('Source %s','来源 %s'),strjoin(S.source.files,', ')); ...
            sprintf(tr('Groups %s','各组样本数 %s'),char(strjoin(compose("%s=%d", ...
                string(run.groupNames(:)),run.groupCounts(:)),', ')))};
        if strcmp(run.method,'pcoa')
            linesText{end+1,1} = sprintf(tr('Uncorrected negative eigenvalue sum %.6g | Lingoes shift %.6g', ...
                '校正前负特征值总和 %.6g | Lingoes 平移量 %.6g'), ...
                ord.uncorrectedNegativeEigenvalueSum,ord.lingoesShift);
            linesText{end+1,1} = tr('Axis percentages use the sum of positive eigenvalues.', ...
                '各轴百分比以正特征值总和为分母。');
        else
            result = run.result;
            if strcmp(run.method,'anosim')
                linesText{end+1,1} = sprintf('R = %.6g',result.statistic);
            else
                linesText{end+1,1} = sprintf('Pseudo-F = %.6g | R^2 = %.6g',result.fStatistic,result.rSquared);
                linesText{end+1,1} = tr( ...
                    'Differences in within-group dispersion can contribute to the result.', ...
                    '组内离散程度的差异也可能影响结果。');
            end
            if run.inputs.permutations > 0
                linesText{end+1,1} = sprintf(tr('Exploratory p = %.6g | %d valid permutations | seed %.0f', ...
                    '探索性 p = %.6g | 有效置换 %d 次 | 种子 %.0f'), ...
                    result.pValue,result.validPermutations,result.randomSeed);
                linesText{end+1,1} = tr('Free shuffles need exchangeable samples. Depth/time autocorrelation can violate this.', ...
                    '自由置换要求样本可交换。深度或时间序列自相关会破坏这一前提。');
            else
                linesText{end+1,1} = tr('Descriptive results only. No permutation p-value was calculated.', ...
                    '当前为描述性结果，未计算置换 p 值。');
            end
        end
        report = strjoin(linesText,newline);
    end


    function drawResults(ordinationAxes,secondaryAxes,run)
        ord = run.ordinateResult;
        coords = ord.coordinates;
        y = zeros(size(coords,1),1);
        explainedY = 0;
        if size(coords,2) > 1
            y = coords(:,2);
            explainedY = ord.proportionExplained(2);
        end
        cla(ordinationAxes,'reset');
        if isempty(run.groups)
            scatter(ordinationAxes,coords(:,1),y,22,[0.16 0.32 0.75],'filled');
        else
            keep = find(run.groupCounts > 0);
            color = lines(numel(keep));
            hold(ordinationAxes,'on');
            for k = 1:numel(keep)
                rows = run.groups == keep(k);
                scatter(ordinationAxes,coords(rows,1),y(rows),22,color(k,:),'filled', ...
                    'DisplayName',sprintf('%s (n=%d)',run.groupNames{keep(k)},nnz(rows)));
            end
            hold(ordinationAxes,'off');
            if numel(keep) <= 8
                legend(ordinationAxes,'show','Location','best','Box','off');
            end
        end
        grid(ordinationAxes,'on');
        title(ordinationAxes,tr('Principal coordinates','主坐标'));
        xlabel(ordinationAxes,sprintf('PCo1 (%.1f%%)',ord.proportionExplained(1)));
        ylabel(ordinationAxes,sprintf('PCo2 (%.1f%%)',explainedY));

        cla(secondaryAxes,'reset');
        if strcmp(run.method,'pcoa')
            axesIndex = 1:numel(ord.eigenvalues);
            yyaxis(secondaryAxes,'left');
            bar(secondaryAxes,axesIndex,ord.eigenvalues);
            ylabel(secondaryAxes,tr('Eigenvalue','特征值'));
            yyaxis(secondaryAxes,'right');
            plot(secondaryAxes,axesIndex,ord.cumulativeProportion,'-o','LineWidth',1.2);
            ylim(secondaryAxes,[0 100]);
            ylabel(secondaryAxes,tr('Cumulative %','累计百分比'));
            xlabel(secondaryAxes,tr('Axis','主坐标轴'));
            title(secondaryAxes,tr('Scree plot','碎石图'));
        elseif run.inputs.permutations == 0
            bar(secondaryAxes,1:numel(run.groupCounts),run.groupCounts);
            xlabel(secondaryAxes,tr('Group index','组编号'));
            ylabel(secondaryAxes,tr('Samples','样本数'));
            title(secondaryAxes,tr('Group sizes','各组样本数'));
        else
            result = run.result;
            if strcmp(run.method,'anosim')
                observed = result.statistic;
                metricLabel = 'ANOSIM R';
            else
                observed = result.fStatistic;
                metricLabel = 'PERMANOVA F';
            end
            finite = isfinite(result.nullDistribution);
            if any(finite)
                histogram(secondaryAxes,result.nullDistribution(finite),'FaceColor',[0.51 0.63 0.86]);
            end
            if isfinite(observed)
                xline(secondaryAxes,observed,'r-',tr('Observed','观测值'));
            else
                text(secondaryAxes,0.06,0.88,tr('Observed F = Inf','观测 F = Inf'),'Units','normalized');
            end
            if any(isinf(result.nullDistribution))
                text(secondaryAxes,0.06,0.98,sprintf(tr('Infinite permutations %d','无穷大的置换统计量 %d'), ...
                    nnz(isinf(result.nullDistribution))),'Units','normalized','VerticalAlignment','top');
            end
            title(secondaryAxes,sprintf(tr('Exploratory p = %.4g','探索性 p = %.4g'),result.pValue));
            xlabel(secondaryAxes,metricLabel);
            ylabel(secondaryAxes,tr('Permutations','置换次数'));
        end
        grid(secondaryAxes,'on');
    end


    function text = tr(english,zh)
        text = english;
        if chinese
            text = zh;
        end
    end
end


function object = label(parent,row,column,text)
object = uilabel(parent,'Text',text);
place(object,row,column);
end


function place(object,row,column)
object.Layout.Row = row;
object.Layout.Column = column;
end


function yes = canStandardize(metric)
yes = any(strcmp(metric,{'euclidean','manhattan'}));
end


function position = windowPosition()
units = get(groot,'Units');
restoreUnits = onCleanup(@()set(groot,'Units',units)); %#ok<NASGU>
set(groot,'Units','pixels');
screen = get(groot,'ScreenSize');
sizePixels = min([1120 710],max([400 400],screen(3:4)-[58 96]));
position = [screen(1:2)+(screen(3:4)-sizePixels)/2,sizePixels];
end
