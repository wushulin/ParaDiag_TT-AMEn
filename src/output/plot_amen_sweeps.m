function figureFiles=plot_amen_sweeps(runs,summary,caseId,example,outputDir)
%PLOT_AMEN_SWEEPS Plot the block history of the table's representative repeat.
row=summary(summary.case_id==string(caseId),:);
if height(row)~=1 || ~row.repetition_plan_complete || ...
        ~isfinite(row.representative_repeat_id)
    error('CODE3:AMEnFigureRepeat','No completed repetition plan with a representative run.');
end
use=arrayfun(@(r) r.completed && strcmp(r.case_spec.id,caseId) && ...
    r.summary.repeat_id==row.representative_repeat_id,runs);
if nnz(use)~=1
    error('CODE3:AMEnFigureRepeat','Expected one record for the representative repeat.');
end
r=runs(use);
blocks=r.block_history;
nt=r.case_spec.Nt;
iterations=row.outer_iterations_representative;
required={'outer_iteration','block_index','accepted','amen_sweeps','reason'};
if ~isfinite(iterations) || iterations<1 || ...
        ~all(ismember(required,blocks.Properties.VariableNames)) || ...
        height(blocks)~=nt*iterations
    error('CODE3:AMEnFigureHistory','Incomplete AMEn block history for the representative repeat.');
end
blocks=sortrows(blocks,{'outer_iteration','block_index'});
sweeps=blocks.amen_sweeps;
sweeps(string(blocks.reason)=="zero_rhs")=0;
if ~isequal(blocks.outer_iteration,repelem((1:iterations)',nt)) || ...
        ~isequal(blocks.block_index,repmat((1:nt)',iterations,1)) || ...
        ~all(blocks.accepted==1) || any(~isfinite(sweeps) | sweeps<0 | sweeps~=fix(sweeps))
    error('CODE3:AMEnFigureHistory','Invalid or duplicate AMEn block records.');
end

if ~isfolder(outputDir), mkdir(outputDir); end
fig=figure('Visible','off','Color','w','Position',[80 80 1120 680]);
cleanup=onCleanup(@() close(fig));
fig.UserData=struct('case_id',caseId,'repeat_id',row.representative_repeat_id, ...
    'run_id',r.summary.run_id,'alpha',r.case_spec.alpha,'eta_target',r.case_spec.eta_target);
ax=axes(fig);
hold(ax,'on');
colors=[0.14 0.34 0.64; 0.00 0.53 0.49; 0.85 0.37 0.16];
x=(1:nt)';
top=max(16,4*ceil(max(sweeps)/4));
for k=1:iterations
    z=sweeps((k-1)*nt+(1:nt));
    color=colors(mod(k-1,size(colors,1))+1,:);
    for j=unique([1:8:nt nt])
        plot3(ax,[j j],[k k],[0 z(j)],'-','Color',0.88+0.12*color, ...
            'LineWidth',0.6,'HandleVisibility','off');
    end
    plot3(ax,x,k*ones(nt,1),z,'-o','Color',color,'LineWidth',1.7, ...
        'MarkerSize',3.3,'MarkerFaceColor',color,'MarkerEdgeColor','w');
end
xlim(ax,[0 nt+3]); ylim(ax,[0.7 iterations+0.3]); zlim(ax,[0 top]);
xticks(ax,unique([1 16:16:nt nt])); yticks(ax,1:iterations); zticks(ax,0:4:top);
xlabel(ax,'Block index'); ylabel(ax,'FGMRES iteration'); zlabel(ax,'AMEn sweeps');
set(ax,'FontName','Times New Roman','FontSize',11,'LineWidth',0.8, ...
    'Box','off','TickDir','out','GridAlpha',0.2,'Projection','orthographic');
grid(ax,'on'); view(ax,[24 19]); pbaspect(ax,[1.9 0.85 1]);

base=[char(example) '_AMEn_iter'];
figureFiles={[base '.pdf'],[base '.png'],[base '.fig']};
exportgraphics(fig,fullfile(outputDir,figureFiles{1}),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(outputDir,figureFiles{2}),'Resolution',600,'BackgroundColor','white');
% Save the editable figure with a visible window when reopened.
fig.Visible='on';
savefig(fig,fullfile(outputDir,figureFiles{3}));
fprintf('%s AMEn sweep figure written to: %s\n',char(example),outputDir);
end
