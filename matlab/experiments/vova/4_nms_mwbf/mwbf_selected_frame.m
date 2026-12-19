function words = mwbf_selected_frame(soft,H)
% Baseline, original 2-step alpha=0.5, tuned 8-step alpha=0.
soft = soft(:);
base = double(soft<0);
syndrome = logical(mod(H*base,2));
words = repmat(base,1,3);
if ~any(syndrome), return, end
[check,var] = find(H);
reliability = abs(soft);
weight = accumarray(check,reliability(var),[size(H,1),1],@min);
weight(isinf(weight)) = 0;
for j = 1:2
    state = base; syn = syndrome;
    if j==1, alpha = 0.5; limit = 2; else, alpha = 0; limit = 8; end
    for it = 1:limit
        score = H'*((2*double(syn)-1).*weight)-alpha*reliability;
        [~,index] = max(score);
        state(index) = 1-state(index);
        syn = xor(syn,logical(H(:,index)));
        if ~any(syn), break, end
    end
    words(:,j+1) = state;
end
end
