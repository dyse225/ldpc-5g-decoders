function run_mwbf_study(bg, db, phase)
% Tune on 2048 frames, evaluate all settings on 10240 independent frames.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'));
Zs = [24 52]; Ks = [528 520]; Z = Zs(bg); K = Ks(bg);
E = 2*K; P = 2*Z; N = (bg==1)*66*Z + (bg==2)*50*Z;
H = nr_ldpc_pcm(bg,Z,E); alphas = [0 0.25 0.5 1];
names = {'NMS_5'};
for a = alphas
    for steps = [2 8]
        for rule = {'final','best_syndrome'}
            names{end+1} = sprintf('a%.2f_s%d_%s',a,steps,rule{1});
        end
    end
end
if strcmp(phase,'tune'), frames = 2048; seed = 120000;
elseif strcmp(phase,'validation'), frames = 10240; seed = 240000;
else, error('Unknown phase'); end
rng(seed+1000*bg+round(100*db),'twister');
counts = zeros(numel(names),5);
for start = 1:64:frames
    count = min(64,frames-start+1);
    bits = int8(randi([0 1],K,count));
    enc = nrLDPCEncode(bits,bg); tx = double(enc(1:E,:));
    v = 10^(-db/10);
    llr = 2*(1-2*tx+sqrt(v)*randn(E,count))/v;
    [soft,~,checks] = nrLDPCDecode([llr;zeros(N-E,count)],bg,5,...
        'Algorithm','Normalized min-sum','ScalingFactor',0.75,...
        'Termination','early','DecisionType','soft','OutputFormat','whole');
    for f = 1:count
        syn = mod(H*double(soft(1:E+P,f)<0),2);
        assert(any(syn)==any(checks(:,f)),'Parity mismatch')
        decisions = mwbf_sweep_frame(soft(1:E+P,f),H,alphas);
        err = sum(decisions(1:K,:) ~= bits(:,f),1)';
        bad = err>0;
        counts = counts + [double(bad),err,double(bad(1) & ~bad),...
            double(~bad(1) & bad),double(any(syn))*ones(numel(names),1)];
    end
    if mod(start-1+count,1024)==0
        fprintf('%s BG%d %.2f %d/%d\n',phase,bg,db,start-1+count,frames);
    end
end
assert(all(counts(:,1)==counts(1,1)-counts(:,3)+counts(:,4)))
T = table(repmat(bg,numel(names),1),repmat(db,numel(names),1),names',...
    repmat(frames,numel(names),1),counts(:,1)/frames,counts(:,2)/(frames*K),...
    counts(:,1),counts(:,2),counts(:,3),counts(:,4),...
    'VariableNames',{'BG','EbN0','Mode','Frames','FER','BER','FE','BE','Recovered','Spoiled'});
writetable(T,fullfile(here,sprintf('study_%s_bg%d_%03d.csv',phase,bg,round(db*100))));
end
