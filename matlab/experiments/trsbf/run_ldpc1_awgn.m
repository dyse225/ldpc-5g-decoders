% Reproduce Figure 5, solid/dashed TRSBF, LDPC1 on AWGN.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..'));
n = 73; rate = 45/n;
% Singer difference set: trace(alpha^i)=0 in GF(8^3), alpha^9=alpha^4+1.
D = [17 33 34 45 53 59 63 66 68];
H = sparse(ismember(mod((0:n-1)-(0:n-1)',n),D));
assert(all(sum(H)==9) && all(sum(H,2)==9));
assert(isequal(full(double(H)*double(H)'),ones(n)+8*eye(n)));
assert(gfrank(full(double(H)),2)==28);
snrDB = (1:6)';
% Digitized Figure 5 y positions in PDF points, decades equally spaced.
berPaper = 10.^(-( [100.52 107.79 119.46 135.77 161.10 195.41]' - 76.166)/((214.983-76.166)/6));
blerPaper = 10.^(-( [81.28 86.44 99.57 114.95 140.68 171.34]' - 76.166)/((214.983-76.166)/6));
frames = zeros(6,1); bitErrors = frames; blockErrors = frames;
for j = 1:numel(snrDB)
    rng(202312+j,'twister');
    sigma = sqrt(1/(2*rate*10^(snrDB(j)/10)));
    while frames(j)<1000 || bitErrors(j)<200 || (snrDB(j)<=5 && blockErrors(j)<300)
        batch = 512;
        % Linear code and symmetric channel: transmit the all-zero word.
        r = 1 + sigma*randn(n,batch);
        z = ldpc_trsbf_decode(r,H,n,45,5);
        frames(j) = frames(j)+batch;
        bitErrors(j) = bitErrors(j)+nnz(z);
        blockErrors(j) = blockErrors(j)+nnz(any(z,1));
    end
end
ber = bitErrors./(n*frames); bler = blockErrors./frames;
result = table(snrDB,frames,bitErrors,blockErrors,ber,berPaper,bler,blerPaper);
disp(result); writetable(result,fullfile(here,'ldpc1_awgn.csv'));
plot_ldpc1_awgn();
