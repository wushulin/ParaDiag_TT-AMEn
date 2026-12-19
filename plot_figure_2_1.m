function plot_figure_2_1(dataDir,figureDir)
%PLOT_FIGURE_2_1 One row per FGMRES iteration: unfolding spectra and TT ranks.
root=fileparts(mfilename('fullpath'));
if nargin<1, dataDir=fullfile(root,'wave_DATA','example_2_1'); end
if nargin<2, figureDir=fullfile(root,'results','paper_figures'); end
s=readtable(fullfile(dataDir,'spatial_unfolding_spectra.csv'));
r=readtable(fullfile(dataDir,'spatial_tt_ranks.csv'));
assert(ismember('outer_iteration',s.Properties.VariableNames), ...
 'Missing required column: outer_iteration.');
assert(ismember('outer_iteration',r.Properties.VariableNames), ...
 'Missing required column: outer_iteration.');
N=max(s.singular_index); Nt=max(s.block); J=max(s.outer_iteration);
assert(isequal(unique(s.outer_iteration),(1:J)'));
assert(height(s)==N*Nt*J && height(r)==Nt*J);
maxRank=max(max(r{:,{'rank_1','rank_2'}}));
tickStep=max(1,ceil(maxRank/6)); rankTicks=unique([1:tickStep:maxRank,maxRank]);
fig=figure('Visible','off','Units','centimeters','Position',[2,2,16.4,5.4*J],'Color','w');
tiledlayout(J,2,'Padding','compact','TileSpacing','compact');
for j=1:J
 t=s(s.outer_iteration==j,:); q=r(r.outer_iteration==j,:);
 assert(height(t)==N*Nt && height(q)==Nt && isequal(q.block,(1:Nt)'));
 indices=sub2ind([N,Nt],t.singular_index,t.block);
 assert(numel(unique(indices))==N*Nt);
 S1=zeros(N,Nt); S2=S1;
 S1(indices)=t.unfolding_1_normalized; S2(indices)=t.unfolding_2_normalized;
 assert(all(isfinite(S1(:))) && all(isfinite(S2(:))));
 assert(all(S1(:)>=0 & S1(:)<=1+1e-12) && all(S2(:)>=0 & S2(:)<=1+1e-12));
 ax1=nexttile; hold(ax1,'on');
 semilogy(ax1,1:N,max(S1,[],2),'-o','Color',[.12,.36,.68], ...
  'LineWidth',1.15,'MarkerSize',3.5,'MarkerFaceColor','none','MarkerIndices',1:2:N);
 semilogy(ax1,1:N,max(S2,[],2),'--x','Color',[.80,.32,.12], ...
  'LineWidth',1.15,'MarkerSize',3.5,'MarkerIndices',2:2:N);
 set(ax1,'YScale','log','YLim',[1e-16,1],'XLim',[1,N], ...
  'YTick',[1e-16,1e-12,1e-8,1e-4,1],'FontName','Times New Roman','FontSize',9);
 xlabel(ax1,'$i$','Interpreter','latex');
 ylabel(ax1,'$\max_n (\sigma_i/\sigma_1)$','Interpreter','latex');
 title(ax1,sprintf('(%c) Iteration %d: singular values',char(96+2*j-1),j),'FontWeight','normal');
 legend(ax1,{'$W_n^{(1)}$','$W_n^{(2)}$'},'Interpreter','latex','Location','northeast','Box','on');
 box(ax1,'on');
 ax2=nexttile; hold(ax2,'on');
 stairs(ax2,1:Nt,q.rank_1,'-','Color',[.12,.36,.68],'LineWidth',1.2);
 stairs(ax2,1:Nt,q.rank_2,'--','Color',[.80,.32,.12],'LineWidth',1.2);
 set(ax2,'XLim',[1,Nt],'YLim',[.5,maxRank+1],'YTick',rankTicks, ...
  'FontName','Times New Roman','FontSize',9);
 xlabel(ax2,'$n$','Interpreter','latex'); ylabel(ax2,'$r_k$','Interpreter','latex');
 title(ax2,sprintf('(%c) Iteration %d: TT ranks',char(96+2*j),j),'FontWeight','normal');
 legend(ax2,{'$r_1$','$r_2$'},'Interpreter','latex','Location','northeast','Box','on'); box(ax2,'on');
end
if ~isfolder(figureDir), mkdir(figureDir); end
exportgraphics(fig,fullfile(figureDir,'figure_2_1_motivation_tt.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(figureDir,'figure_2_1_motivation_tt.png'),'Resolution',200);
close(fig);
end
