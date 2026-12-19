function words = mwbf_sweep_frame(soft,H,alphas)
% Two and eight steps, final decision and smallest-syndrome decision.
% Smallest-syndrome search includes the original NMS decision, ties keep
% the earlier decision. Channel-independent, no knowledge of transmitted bits.
soft = soft(:);
base = double(soft<0);
syn0 = logical(mod(H*base,2));
words = repmat(base,1,1+numel(alphas)*4);
if ~any(syn0), return, end
[check,var] = find(H);
reliability = abs(soft);
weight = accumarray(check,reliability(var),[size(H,1),1],@min);
weight(isinf(weight)) = 0;
for a = 1:numel(alphas)
    state = base; syn = syn0;
    best = base; bestCount = nnz(syn);
    for it = 1:8
        score = H'*((2*double(syn)-1).*weight)-alphas(a)*reliability;
        [~,index] = max(score);
        state(index) = 1-state(index);
        syn = xor(syn,logical(H(:,index)));
        count = nnz(syn);
        if count < bestCount
            best = state; bestCount = count;
        end
        if it==2 || it==8 || count==0
            if it<=2, targets = 1; else, targets = 2; end
            if count==0 && it<=2, targets = [1 2]; end
            for step = targets
                offset = 2*(step-1);
                words(:,1+(a-1)*4+offset+1) = state;
                words(:,1+(a-1)*4+offset+2) = best;
            end
        end
        if count==0, break, end
    end
end
end
