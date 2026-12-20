function run_mwbf_curves_10k(bg,part,extended)
if nargin < 3, extended = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'));
Zs = [24 52]; Ks = [528 520]; Z = Zs(bg); K = Ks(bg);
E = 2*K; P = 2*Z; N = (bg==1)*66*Z + (bg==2)*50*Z;
H = nr_ldpc_pcm(bg,Z,E); grid = 0.5:0.25:3.5;
suffix = '';
if extended==1
    grid = 3.75:0.25:5;
    suffix = '_high';
elseif extended==2
    grid = [2.8 2.85 2.9 2.95];
    suffix = '_refine';
end
names = {'NMS_3','NMS3_MWBF2_a05','NMS3_WBF8_a0',...
    'NMS_5','NMS5_MWBF2_a05','NMS5_WBF8_a0'};
allRows = cell(0,12); frames = 10240;
for db = grid(part:2:end)
    rng(410000+1000*bg+round(100*db),'twister');
    counts = zeros(6,4);
    for batch = 1:160
        bits = int8(randi([0 1],K,64));
        enc = nrLDPCEncode(bits,bg); tx = double(enc(1:E,:));
        v = 10^(-db/10);
        llr = 2*(1-2*tx+sqrt(v)*randn(E,64))/v;
        in = [llr;zeros(N-E,64)];
        soft3 = nrLDPCDecode(in,bg,3,'Algorithm','Normalized min-sum',...
            'ScalingFactor',0.75,'Termination','early','DecisionType','soft','OutputFormat','whole');
        soft5 = nrLDPCDecode(in,bg,5,'Algorithm','Normalized min-sum',...
            'ScalingFactor',0.75,'Termination','early','DecisionType','soft','OutputFormat','whole');
        for f = 1:64
            a = mwbf_selected_frame(soft3(1:P+E,f),H);
            b = mwbf_selected_frame(soft5(1:P+E,f),H);
            err = sum([a(1:K,:),b(1:K,:)]~=bits(:,f),1)';
            bad = err>0; baseline = bad([1 1 1 4 4 4]);
            counts = counts+[double(bad),err,double(baseline & ~bad),double(~baseline & bad)];
        end
    end
    assert(all(counts(:,1)==counts([1 1 1 4 4 4],1)-counts(:,3)+counts(:,4)))
    for j = 1:6
        allRows(end+1,:) = {bg,db,names{j},frames,counts(j,1),counts(j,2),...
            counts(j,1)/frames,counts(j,2)/(frames*K),counts(j,3),counts(j,4),Z,K};
    end
    T = cell2table(allRows,'VariableNames',{'BG','EbN0','Mode','Frames','FE','BE',...
        'FER','BER','Recovered','Spoiled','Z','K'});
    writetable(T,fullfile(here,sprintf('curves10k_bg%d_part%d%s.csv',bg,part,suffix)));
    fprintf('BG%d %.2f dB FER %s\n',bg,db,mat2str(counts(:,1)'/frames,4));
end
end
