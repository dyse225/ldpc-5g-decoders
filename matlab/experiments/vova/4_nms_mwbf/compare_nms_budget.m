function compare_nms_budget(bg,db)
% Same 10240 frames: NMS 5/8/13 vs NMS 5 plus BF.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'));
Zs = [24 52]; Ks = [528 520]; Z = Zs(bg); K = Ks(bg);
E = 2*K; P = 2*Z; N = (bg==1)*66*Z + (bg==2)*50*Z;
H = nr_ldpc_pcm(bg,Z,E); frames = 10240;
names = {'NMS_5','NMS5_MWBF2_a05','NMS5_WBF8_a0','NMS_8','NMS_13'};
counts = zeros(5,2);
rng(240000+1000*bg+round(100*db),'twister');
for batch = 1:160
    bits = int8(randi([0 1],K,64));
    enc = nrLDPCEncode(bits,bg); tx = double(enc(1:E,:));
    v = 10^(-db/10);
    llr = 2*(1-2*tx+sqrt(v)*randn(E,64))/v;
    in = [llr;zeros(N-E,64)];
    soft = nrLDPCDecode(in,bg,5,'Algorithm','Normalized min-sum',...
        'ScalingFactor',0.75,'Termination','early','DecisionType','soft','OutputFormat','whole');
    a = nrLDPCDecode(in,bg,8,'Algorithm','Normalized min-sum',...
        'ScalingFactor',0.75,'Termination','early');
    b = nrLDPCDecode(in,bg,13,'Algorithm','Normalized min-sum',...
        'ScalingFactor',0.75,'Termination','early');
    for f = 1:64
        words = mwbf_selected_frame(soft(1:P+E,f),H);
        err = sum([words(1:K,:),a(:,f),b(:,f)]~=bits(:,f),1)';
        counts = counts+[double(err>0),err];
    end
end
T = table(repmat(bg,5,1),repmat(db,5,1),names',repmat(frames,5,1),...
    counts(:,1)/frames,counts(:,2)/(frames*K),counts(:,1),counts(:,2),...
    'VariableNames',{'BG','EbN0','Mode','Frames','FER','BER','FE','BE'});
writetable(T,fullfile(here,sprintf('budget_bg%d_%03d.csv',bg,round(db*100))));
fprintf('BG%d %.2f FER %s\n',bg,db,mat2str(counts(:,1)'/frames,4))
end
