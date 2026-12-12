function exportPortableProfiles(curves, solver_names, options, path_stamp)
%EXPORTPORTABLEPROFILES Show exactly the computed curves without figure/JVM.
    if isfield(options,'plot_options') && ~isempty(fieldnames(options.plot_options))
        printOptiProfilerMessage('WARNING', ...
            'Portable SVG/HTML output uses its own style; native plot_options were not applied.');
    end
    panels = struct('title', {}, 'xlabel', {}, 'ylabel', {}, 'curves', {}, 'labels', {}, 'note', {}, 'include_zero', {}, 'ylim', {});
    names = {'perf','data','log_ratio'};
    % The names of the files and of their folders are those of the PDF profiles.
    file_names = {'perf','data','log-ratio'};
    labels = {'performance profile','data profile','log-ratio profile'};
    mode_labels = struct('hist','History-based','out','Output-based');
    mode_folders = struct('hist','history-based','out','output-based');
    summarize = [options.(ProfileOptionKey.SUMMARIZE_PERFORMANCE_PROFILES.value), ...
        options.(ProfileOptionKey.SUMMARIZE_DATA_PROFILES.value), ...
        options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value)];
    if options.(ProfileOptionKey.SEMILOGX.value)
        xlabels = {'log2(evaluation ratio)','log2(1 + evaluations/(dimension+1))','Sorted problem/run index'};
    else
        xlabels = {'Evaluation ratio','Evaluations/(dimension+1)','Sorted problem/run index'};
    end
    for i_tol = 1:numel(curves)
        for mode = {'hist','out'}
            for kind = 1:numel(names)
                record = curves{i_tol}.(mode{1});
                if ~isfield(record,names{kind}), continue; end
                source = record.(names{kind});
                if kind<3
                    source = source(:,end)'; % Same mean curves used by scores.
                    % Profiles are step functions, not linear interpolation.
                    for s=1:numel(source)
                        if isempty(source{s}), continue; end
                        x=repelem(source{s}(1,:),2); y=repelem(source{s}(2,:),2);
                        source{s}=[x(2:end);y(1:end-1)];
                    end
                end
                if all(cellfun(@isempty,source)), continue; end
                % A profile is a proportion: its axis goes from 0 to 1, whatever the curves reach.
                p = struct('title',sprintf('%s %s, tolerance 1e-%d',mode_labels.(mode{1}),labels{kind},i_tol), ...
                    'xlabel',xlabels{kind},'ylabel','Proportion solved', ...
                    'curves',{source},'labels',{solver_names},'note','','include_zero',kind==3,'ylim',[0,1]);
                if kind==3, p.ylabel='log2(work solver 1 / work solver 2)'; p.ylim=[]; end
                % Summary options select panels exactly as in native figures;
                % individual profiles still retain every computed curve.
                if summarize(kind) && (strcmp(mode{1},'hist') || options.(ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value))
                    panels(end+1)=p; %#ok<AGROW>
                end
                % The single profiles go where the PDF profiles go, so that the folder of the
                % experiment holds the summary and its README describes what is there.
                folder = fullfile(path_stamp,'detailed_profiles',sprintf('%s_%s',file_names{kind},mode_folders.(mode{1})));
                if ~isfolder(folder), mkdir(folder); end
                writeCurveSvg(fullfile(folder,sprintf('%s_%s_%d.svg',file_names{kind},mode{1},i_tol)),p,p.title);
            end
        end
    end
    if ~isempty(panels)
        writeCurveSvg(fullfile(path_stamp,'summary.svg'),panels,'OptiProfiler profiles');
    end
    writeGraphicsIndex(path_stamp,'Native graphics or PDF export is unavailable. SVG uses the same computed curves; scores and raw data are unchanged.');
end
