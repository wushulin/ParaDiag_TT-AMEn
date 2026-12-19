function run_full_reproduction()
% Run the quick check and all paper experiments.
root = fileparts(mfilename('fullpath'));
cd(root);
maxNumCompThreads(8);
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
batchDir = fullfile(root,'results','full_rerun',stamp);
mkdir(batchDir);
diary(fullfile(batchDir,'full_run.log'));
cleanup = onCleanup(@() diary('off'));
names = {'quick_tests','example_2_1','calibrate_alpha','calibrate_eta','E1','E2','E3','Q','figure_6_1'};
state = struct('started_at',char(datetime('now')), 'updated_at','', ...
    'status','running','current_stage','quick_tests','threads',maxNumCompThreads, ...
    'root',root,'batch_directory',batchDir, ...
    'stage_names',{names},'stage_status',{repmat({'pending'},size(names))}, ...
    'output_directories',{repmat({''},size(names))}, ...
    'errors',{repmat({''},size(names))});
write_state(batchDir,state);
fprintf('FULL RERUN STARTED: %s\n',batchDir);
for k=1:numel(names)
    state.current_stage=names{k}; state.stage_status{k}='running';
    write_state(batchDir,state);
    fprintf('\n===== STAGE %d/%d: %s =====\n',k,numel(names),names{k});
    try
        if k==1
            run_quick_checks();
        elseif ismember(names{k},{'calibrate_alpha','calibrate_eta'})
            state.output_directories{k}=run_parameter_study(names{k});
        else
            state.output_directories{k}=run_experiments(names{k});
        end
        state.stage_status{k}='finished';
    catch ME
        state.stage_status{k}='failed';
        state.errors{k}=getReport(ME,'extended','hyperlinks','off');
        fprintf(2,'%s\n',state.errors{k});
        if k==1
            state.status='failed_tests'; write_state(batchDir,state); rethrow(ME);
        end
    end
    write_state(batchDir,state);
end
state.current_stage='';
if any(strcmp(state.stage_status,'failed'))
    state.status='finished_with_errors';
else
    state.status='finished';
end
write_state(batchDir,state);
fprintf('\nFULL RERUN ENDED: %s\nStatus: %s\n',batchDir,state.status);
end

function write_state(folder,state)
state.updated_at=char(datetime('now'));
payload=jsonencode(state,'PrettyPrint',true);
target=fullfile(folder,'status.json');
temporary=[target '.tmp'];
fid=fopen(temporary,'w','n','UTF-8');
if fid<0, error('Rerun:StatusWrite','Cannot write status file.'); end
fwrite(fid,payload,'char'); fclose(fid);
movefile(temporary,target,'f');
end
