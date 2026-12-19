function plot_layered_curves()
here = fileparts(mfilename('fullpath'));
for bg = 1:2
    a = readtable(fullfile(here,sprintf('layered_curve_bg%d_part1.csv',bg)));
    b = readtable(fullfile(here,sprintf('layered_curve_bg%d_part2.csv',bg)));
    T = sortrows([a;b],{'EbN0','Decoder'});
    assert(height(T)==52 && numel(unique(T.EbN0))==13 && all(T.Frames==1024))
    for db = unique(T.EbN0)'
        subset = T(T.EbN0==db,:);
        for it = [3 5]
            baseline = subset(strcmp(subset.Decoder,sprintf('NMS_%d',it)),:);
            hybrid = subset(strcmp(subset.Decoder,sprintf('NMS_MWBF_%d_2',it)),:);
            assert(hybrid.FE==baseline.FE-hybrid.Recovered+hybrid.Spoiled)
        end
    end
    writetable(T,fullfile(here,sprintf('layered_curves_bg%d.csv',bg)));
    fig = figure('Visible','off','Color','white','Position',[0 0 1450 650]);
    theme(fig,'light');
    tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
    names = {'NMS_3','NMS_MWBF_3_2','NMS_5','NMS_MWBF_5_2'};
    labels = {'NMS 3','NMS 3 + MWBF 2','NMS 5','NMS 5 + MWBF 2'};
    styles = {'-o','-s','-^','-d'};
    colors = [0 0.35 0.7;0.8 0.2 0.1;0 0.5 0.25;0.55 0.2 0.7];
    for metric = {'FER','BER'}
        ax = nexttile;
        for j = 1:4
            subset = T(strcmp(T.Decoder,names{j}),:);
            values = subset.(metric{1});
            values(values==0) = NaN;
            semilogy(ax,subset.EbN0,values,styles{j},'Color',colors(j,:),'LineWidth',1.6);
            hold on
        end
        grid on; xlabel('E_b/N_0, dB'); ylabel(metric{1});
        title(sprintf('BG%d, K = %d, BPSK, R = 1/2',bg,528*(bg==1)+520*(bg==2)));
        legend(labels,'Location','southwest');
        set(ax,'FontSize',13,'FontName','Times New Roman');
    end
    exportgraphics(fig,fullfile(here,sprintf('layered_curves_bg%d.png',bg)),'Resolution',150);
    close(fig)
    fprintf('BG%d verified %d records\n',bg,height(T));
end
end
