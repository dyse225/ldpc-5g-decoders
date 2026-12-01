function plot_ldpc1_awgn()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..'));
r = readtable(fullfile(here,'ldpc1_awgn.csv'));
model = struct('EbN0dB',r.snrDB,'numFrames',r.frames,'ber',r.ber,'fer',r.bler);
paper = model;
paper.ber = r.berPaper;
paper.fer = r.blerPaper;
fig = ldpc_plot_results([model paper],{'Моделирование','Статья, рис. 5'}, ...
    'TRSBF, LDPC(73,45), BPSK / AWGN',struct('layout','column'));
theme(fig,'light');
for ax = reshape(findall(fig,'Type','axes'),1,[])
    ax.Toolbar.Visible = 'off';
end
set(findall(fig,'Type','axes'),'XColor','k','YColor','k','Color','w');
set(findall(fig,'Type','text'),'Color','k');
set(findall(fig,'Type','legend'),'TextColor','k');
exportgraphics(fig,fullfile(here,'ldpc1_awgn.png'),'BackgroundColor','white','Resolution',180);
close(fig);
end

