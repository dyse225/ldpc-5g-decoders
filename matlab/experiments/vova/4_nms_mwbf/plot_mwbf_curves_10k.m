function plot_mwbf_curves_10k()
here = fileparts(mfilename('fullpath'));
names = {'NMS_3','NMS3_MWBF2_a05','NMS3_WBF8_a0',...
    'NMS_5','NMS5_MWBF2_a05','NMS5_WBF8_a0'};
labels = {'NMS 3','NMS 3 + MWBF 2','NMS 3 + WBF 8',...
    'NMS 5','NMS 5 + MWBF 2','NMS 5 + WBF 8'};
styles = {'--o','--s','--d','-o','-s','-d'};
colors = [0 0.35 0.7;0.8 0.2 0.1;0.55 0.2 0.7];
for bg = 1:2
    a = readtable(fullfile(here,sprintf('curves10k_bg%d_part1.csv',bg)));
    b = readtable(fullfile(here,sprintf('curves10k_bg%d_part2.csv',bg)));
    c = readtable(fullfile(here,sprintf('curves10k_bg%d_part1_high.csv',bg)));
    d = readtable(fullfile(here,sprintf('curves10k_bg%d_part2_high.csv',bg)));
    T = [a;b;c;d];
    if bg==2
        e = readtable(fullfile(here,'curves10k_bg2_part1_refine.csv'));
        f = readtable(fullfile(here,'curves10k_bg2_part2_refine.csv'));
        T = [T;e;f];
    end
    T = sortrows(T,{'EbN0','Mode'});
    assert(height(T)==114+24*(bg==2) && ...
        numel(unique(T.EbN0))==19+4*(bg==2) && all(T.Frames==10240))
    for db = unique(T.EbN0)'
        subset = T(T.EbN0==db,:);
        for it = [3 5]
            baseline = subset(strcmp(subset.Mode,sprintf('NMS_%d',it)),:);
            subset2 = subset(startsWith(subset.Mode,sprintf('NMS%d_',it)),:);
            assert(all(subset2.FE==baseline.FE-subset2.Recovered+subset2.Spoiled))
        end
    end
    writetable(T,fullfile(here,sprintf('curves10k_bg%d.csv',bg)));
    fig = figure('Visible','off','Color','white','Position',[0 0 1450 650]);
    theme(fig,'light'); tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
    for metric = {'FER','BER'}
        ax = nexttile;
        for j = 1:6
            subset = T(strcmp(T.Mode,names{j}),:);
            values = subset.(metric{1});
            if strcmp(metric{1},'BER')
                assert(any(values>=1e-5 & values<=1e-4),...
                    'BG%d %s has no visible point at or below BER 1e-4',bg,names{j});
                values(values<1e-5) = NaN;
            else
                values(values==0) = NaN;
            end
            semilogy(ax,subset.EbN0,values,styles{j},...
                'Color',colors(mod(j-1,3)+1,:),'LineWidth',1.5);
            hold on
        end
        grid on; xlabel('E_b/N_0, dB'); ylabel(metric{1});
        if strcmp(metric{1},'BER'), ylim(ax,[1e-5 1]); end
        title(sprintf('BG%d, K = %d, BPSK, R = 1/2',bg,528*(bg==1)+520*(bg==2)));
        legend(labels,'Location','southwest');
        set(ax,'FontSize',13,'FontName','Times New Roman');
    end
    exportgraphics(fig,fullfile(here,sprintf('curves10k_bg%d.png',bg)),'Resolution',160);
    close(fig)
    fprintf('BG%d checked %d rows\n',bg,height(T));
end
end
