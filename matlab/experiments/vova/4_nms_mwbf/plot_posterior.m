function plot_posterior()
here = fileparts(mfilename('fullpath'));
for bg = 1:2
    allRows = table();
    baseline = table();
    for suffix = {'','_high'}
        new = readtable(fullfile(here,sprintf('bg%d_posterior%s.csv',bg,suffix{1})));
        old = readtable(fullfile(here,sprintf('bg%d%s.csv',bg,suffix{1})));
        assert(height(new)==height(old))
        assert(all(new.FE(1:4:end)==old.FE(2:4:end)))
        assert(all(new.FE(3:4:end)==old.FE(4:4:end)))
        assert(all(new.BE(1:4:end)==old.BE(2:4:end)))
        assert(all(new.BE(3:4:end)==old.BE(4:4:end)))
        allRows = [allRows; new];
        baseline = [baseline; old];
    end
    fig = figure('Visible','off','Color','white','Position',[0 0 1450 650]);
    theme(fig,'light');
    tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
    for metric = {'FER','BER'}
        ax = nexttile;
        styles = {'-o','-s','-^','-d'};
        colors = [0 0.35 0.7; 0.8 0.2 0.1; 0 0.5 0.25; 0.55 0.2 0.7];
        for j = 1:4
            idx = j:4:height(allRows);
            values = allRows.(metric{1})(idx);
            values(values==0) = NaN;
            semilogy(ax,allRows.EbN0(idx),values,styles{j},...
                'Color',colors(j,:),'LineWidth',1.6);
            hold on
        end
        for j = [1 3]
            idx = j:4:height(baseline);
            values = baseline.(metric{1})(idx);
            values(values==0) = NaN;
            semilogy(ax,baseline.EbN0(idx),values,'--','LineWidth',1.4,...
                'Color',colors(j,:));
        end
        grid on; xlabel('E_b/N_0, dB'); ylabel(metric{1});
        title(sprintf('BG%d, K = %d, BPSK, R = 1/2',bg,allRows.K(1)));
        legend('3+2 channel','3+2 NMS output','5+2 channel',...
            '5+2 NMS output','NMS 3','NMS 5','Location','southwest');
        set(ax,'FontSize',13,'FontName','Times New Roman');
    end
    exportgraphics(fig,fullfile(here,sprintf('bg%d_posterior.png',bg)),'Resolution',150);
    close(fig)
    fprintf('BG%d: channel curves match previous FE and BE\n',bg);
end
end
