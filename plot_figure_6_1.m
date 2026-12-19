function [pdfFile,pngFile]=plot_figure_6_1(csvFile,outputDir)
%PLOT_FIGURE_6_1 Draw the E1 alpha_th residual-bound diagnostic.
% Export a vector PDF and a 600 dpi PNG from the supplied CSV data.

arguments
    csvFile (1,:) char = ''
    outputDir (1,:) char = ''
end

root=fileparts(mfilename('fullpath'));
if isempty(csvFile)
    csvFile=fullfile(root,'wave_DATA','figure_6_1', ...
        'figure_6_1_residual_bounds.csv');
end
if isempty(outputDir)
    outputDir=fullfile(root,'results','paper_figures');
end
if ~isfile(csvFile)
    error('CODE3:Figure61Data','Missing Figure 6.1 data: %s',csvFile);
end
if ~isfolder(outputDir), mkdir(outputDir); end

data=readtable(csvFile,'TextType','string', ...
    'VariableNamingRule','preserve');
required={'outer_solver','iteration','actual_relative_residual', ...
    'primary_bound','secondary_bound'};
missing=setdiff(required,data.Properties.VariableNames);
if ~isempty(missing)
    error('CODE3:Figure61Data','Missing columns: %s',strjoin(missing,', '));
end
solvers=["richardson","fgmres"];
expectedSolvers=sort(["richardson";"fgmres"]);
if ~isequal(sort(unique(data.outer_solver)),expectedSolvers)
    error('CODE3:Figure61Data', ...
        'Expected Richardson and FGMRES records only.');
end
if any(data.actual_relative_residual<=0) || ...
        any(~isfinite(data.actual_relative_residual)) || ...
        any(data.primary_bound<=0) || any(~isfinite(data.primary_bound))
    error('CODE3:Figure61Data', ...
        'Actual residuals and primary bounds must be positive and finite.');
end
fgmres=data.outer_solver=="fgmres";
if any(data.secondary_bound(fgmres)<=0) || ...
        any(~isfinite(data.secondary_bound(fgmres)))
    error('CODE3:Figure61Data', ...
        'FGMRES secondary bounds must be positive and finite.');
end

fig=figure('Visible','off','Color','w','Units','pixels', ...
    'Position',[100,100,1280,620]);
layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
fontName='Times New Roman';
colors=struct('actual',[0.05,0.05,0.05], ...
    'primary',[0.12,0.35,0.64],'secondary',[0.72,0.20,0.18]);

for q=1:numel(solvers)
    solver=solvers(q);
    part=sortrows(data(data.outer_solver==solver,:),'iteration');
    ax=nexttile(layout,q); hold(ax,'on');
    plot(ax,part.iteration,log10(part.actual_relative_residual), ...
        '-o','Color',colors.actual,'LineWidth',1.8,'MarkerSize',6, ...
        'MarkerFaceColor','w','DisplayName','Observed residual');
    if solver=="richardson"
        primaryName='Product bound';
    else
        primaryName='Chebyshev bound';
    end
    plot(ax,part.iteration,log10(part.primary_bound), ...
        '--s','Color',colors.primary,'LineWidth',1.6,'MarkerSize',6, ...
        'MarkerFaceColor','w','DisplayName',primaryName);
    if solver=="fgmres"
        plot(ax,part.iteration,log10(part.secondary_bound), ...
            ':^','Color',colors.secondary,'LineWidth',1.8,'MarkerSize',6, ...
            'MarkerFaceColor','w','DisplayName','Geometric bound');
    end
    grid(ax,'on'); box(ax,'on');
    ax.GridAlpha=0.18; ax.MinorGridAlpha=0.10;
    ax.FontName=fontName; ax.FontSize=16; ax.LineWidth=0.8;
    ax.XTick=part.iteration';
    xlim(ax,[min(part.iteration)-0.2,max(part.iteration)+0.2]);
    ylim(ax,[-10,0]); yticks(ax,-10:2:0);
    xlabel(ax,'Iteration','FontName',fontName,'FontSize',16);
    if q==1
        ylabel(ax,'$\log_{10}(R)$','Interpreter','latex','FontSize',16);
    end
    if solver=="fgmres"
        solverTitle='FGMRES';
    else
        solverTitle='Richardson';
    end
    title(ax,sprintf('(%c) %s','a'+q-1,solverTitle), ...
        'FontName',fontName,'FontWeight','normal','FontSize',17);
    legend(ax,'Location','southoutside','Orientation','vertical', ...
        'Box','off','FontName',fontName, ...
        'FontSize',16);
end

pdfFile=fullfile(outputDir,'figure_6_1_residual_bounds.pdf');
pngFile=fullfile(outputDir,'figure_6_1_residual_bounds.png');
exportgraphics(fig,pdfFile,'ContentType','vector', ...
    'BackgroundColor','white');
exportgraphics(fig,pngFile,'Resolution',600,'BackgroundColor','white');
close(fig);
fprintf('Figure 6.1 vector PDF: %s\n',pdfFile);
fprintf('Figure 6.1 600 dpi PNG: %s\n',pngFile);
end
