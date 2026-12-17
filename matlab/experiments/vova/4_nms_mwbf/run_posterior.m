function run_posterior(bg,extended)
if nargin < 2, extended = false; end
% Run separately for BG1 and BG2. Use nms_mwbf_decode from Matvey, c9781c2.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'));
addpath(fullfile(here,'decoder'),'-begin');
assert(ismember(bg,[1 2]))
Z = [24 52];
Kbits = [528 520];
K = Kbits(bg);
E = 2*K;
P = 2*Z(bg);
H = nr_ldpc_pcm(bg,Z(bg),E);
opts = struct('alpha_nms',0.75,'alpha_w',0.5,'n_flip',1,'punctured',1:P);
limits = [3 2; 3 2; 5 2; 5 2];
snr = 1:0.5:4.5;
suffix = '_posterior';
if extended
    snr = 5:0.5:6.5;
    suffix = '_posterior_high';
end
base = fullfile(here,sprintf('bg%d%s',bg,suffix));
frames = 1024;
rng(502+bg+100*extended,'twister');
out = zeros(0,14);
for db = snr
    bits = int8(randi([0 1],K,frames));
    coded = nrLDPCEncode(bits,bg);
    tx = double(coded(1:E,:));
    assert(~any(mod(double(H)*[double(bits(1:P,:));tx],2),'all'))
    variance = 10^(-db/10); % real BPSK, R = 1/2
    y = 1-2*tx + sqrt(variance)*randn(E,frames);
    llr = [zeros(P,frames);2*y/variance];
    errors = zeros(frames,4);
    steps = zeros(frames,4,2);
    for f = 1:frames
        for j = 1:4
            opts.I_nms = limits(j,1);
            opts.I_mwbf = limits(j,2);
            if mod(j,2)==0, opts.mwbf_reliability='posterior'; else, opts.mwbf_reliability='channel'; end
            [word,~,info] = nms_mwbf_decode(llr(:,f),H,opts);
            errors(f,j) = nnz(word(1:K) ~= bits(:,f));
            steps(f,j,:) = [info.iter_nms info.iter_mwbf];
        end
    end
    for j = 1:4
        bad = errors(:,j)>0;
        recovered = nnz(errors(:,1)>0 & ~bad);
        spoiled = nnz(errors(:,1)==0 & bad);
        out(end+1,:) = [bg K db limits(j,:) frames nnz(bad) sum(errors(:,j)) ...
            mean(bad) mean(errors(:,j))/K mean(steps(:,j,1)) mean(steps(:,j,2)) recovered spoiled];
    end
    T = array2table(out,'VariableNames',{'BG','K','EbN0','NMS','MWBF','Frames','FE','BE',...
        'FER','BER','AvgNMS','AvgMWBF','RecoveredVsChannel3','SpoiledVsChannel3'});
    T.Reliability = repmat({'channel';'posterior';'channel';'posterior'},height(T)/4,1);
    writetable(T,[base '.csv']);
    save([base '.mat'],'T','opts','limits','snr','Z','frames');
    fprintf('BG%d %.1f dB FE: %d %d %d %d\n',bg,db,sum(errors>0,1));
end
end
