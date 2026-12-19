function [word, success, info] = layered_nms_mwbf_decode(llr, bg, Z, maxNMS, maxMWBF, alphaNMS, alphaMWBF)
% MATLAB layered NMS followed by MWBF using NMS posterior LLRs.
% llr contains the E transmitted LLRs after simplified rate recovery.
% Full codewords only, without filler bits. E must be divisible by Z.
llr = llr(:);
assert(ismember(bg,[1 2]) && mod(numel(llr),Z)==0)
assert(maxNMS>=1 && maxMWBF>=0 && alphaNMS>0 && alphaNMS<=1 && alphaMWBF>=0)
E = numel(llr);
P = 2*Z;
N = (bg==1)*66*Z + (bg==2)*50*Z;
assert(E<=N)
H = nr_ldpc_pcm(bg,Z,E);
fullInput = [llr;zeros(N-E,1)];
[soft, iterations, parity] = nrLDPCDecode(fullInput,bg,maxNMS,...
    'Algorithm','Normalized min-sum','ScalingFactor',alphaNMS,...
    'Termination','early','DecisionType','soft','OutputFormat','whole');
assert(numel(soft)==N+P)
soft = soft(1:P+E);
word = double(soft<0);
syndrome = mod(H*word,2);
info = struct('iter_nms',iterations,'iter_mwbf',0,...
    'nms_full_syndrome_nonzero',any(parity),'nms_reduced_syndrome_nonzero',any(syndrome));
success = ~any(syndrome);
if success || maxMWBF==0
    return
end
[check,var] = find(H);
reliability = abs(soft);
weight = accumarray(check,reliability(var),[size(H,1),1],@min);
weight(isinf(weight)) = 0;
for it = 1:maxMWBF
    score = H'*((2*syndrome-1).*weight)-alphaMWBF*reliability;
    [~,index] = max(score);
    word(index) = 1-word(index);
    info.iter_mwbf = it;
    syndrome = mod(H*word,2);
    if ~any(syndrome)
        success = true;
        return
    end
end
end
