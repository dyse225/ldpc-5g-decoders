function run_layered_curves(bg, part)
% Paired 3/5-iteration NMS and NMS+MWBF, independently reproducible points.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'));
addpath(fullfile(here,'decoder'),'-begin');
Zs = [24 52]; Ks = [528 520]; Z = Zs(bg); K = Ks(bg);
E = 2*K; N = (bg==1)*66*Z + (bg==2)*50*Z;
grid = 0.5:0.25:3.5;
points = grid(part:2:end);
limits = [3 0;3 2;5 0;5 2];
names = {'NMS_3','NMS_MWBF_3_2','NMS_5','NMS_MWBF_5_2'};
rows = cell(0,12);
for db = points
    rng(87000+bg*1000+round(db*100),'twister');
    counts = zeros(4,4);
    corrected = zeros(2,1); spoiled = zeros(2,1); parityMismatch = 0;
    for batch = 1:16
        bits = int8(randi([0 1],K,64));
        encoded = nrLDPCEncode(bits,bg);
        tx = double(encoded(1:E,:));
        variance = 10^(-db/10);
        llr = 2*(1-2*tx+sqrt(variance)*randn(E,64))/variance;
        input = [llr;zeros(N-E,64)];
        ref3 = nrLDPCDecode(input,bg,3,'Algorithm','Normalized min-sum',...
            'ScalingFactor',0.75,'Termination','early');
        ref5 = nrLDPCDecode(input,bg,5,'Algorithm','Normalized min-sum',...
            'ScalingFactor',0.75,'Termination','early');
        for f = 1:64
            errors = zeros(4,1);
            for j = 1:4
                [word,~,info] = layered_nms_mwbf_decode(llr(:,f),bg,Z,...
                    limits(j,1),limits(j,2),0.75,0.5);
                errors(j) = nnz(word(1:K)~=bits(:,f));
                counts(j,:) = counts(j,:)+[errors(j)>0,errors(j),info.iter_nms,info.iter_mwbf];
                if j==1, assert(isequal(int8(word(1:K)),ref3(:,f))), end
                if j==3, assert(isequal(int8(word(1:K)),ref5(:,f))), end
                parityMismatch = parityMismatch + ...
                    (info.nms_full_syndrome_nonzero ~= info.nms_reduced_syndrome_nonzero);
            end
            for j = 1:2
                corrected(j) = corrected(j)+(errors(2*j-1)>0 && errors(2*j)==0);
                spoiled(j) = spoiled(j)+(errors(2*j-1)==0 && errors(2*j)>0);
            end
        end
    end
    for j = 1:4
        pair = ceil(j/2);
        if mod(j,2)==0, recovered = corrected(pair); harmed = spoiled(pair);
        else, recovered = 0; harmed = 0; end
        rows(end+1,:) = {bg,db,names{j},1024,counts(j,1),counts(j,2),...
            counts(j,1)/1024,counts(j,2)/(1024*K),counts(j,3)/1024,...
            counts(j,4)/1024,recovered,harmed};
    end
    assert(parityMismatch==0,'Full and reduced parity disagree')
    T = cell2table(rows,'VariableNames',{'BG','EbN0','Decoder','Frames','FE','BE',...
        'FER','BER','AvgNMS','AvgMWBF','Recovered','Spoiled'});
    writetable(T,fullfile(here,sprintf('layered_curve_bg%d_part%d.csv',bg,part)));
    fprintf('BG%d %.2f dB FE %s\n',bg,db,mat2str(counts(:,1)'));
end
end
