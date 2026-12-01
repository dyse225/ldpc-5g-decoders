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
for ax = reshape(findall(fig,'Type','axes'),1,[])
    ax.Toolbar.Visible = 'off';
end
exportgraphics(fig,fullfile(here,'ldpc1_awgn.png'),'Resolution',180);
close(fig);
end

