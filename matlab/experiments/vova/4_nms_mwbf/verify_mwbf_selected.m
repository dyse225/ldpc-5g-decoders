function verify_mwbf_selected()
% Check the faster three-curve implementation against the exhaustive sweep.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','..'));
rng(991,'twister');
for bg = 1:2
    Zs = [24 52]; Ks = [528 520]; Z = Zs(bg); K = Ks(bg);
    E = 2*K; P = 2*Z; N = (bg==1)*66*Z + (bg==2)*50*Z;
    H = nr_ldpc_pcm(bg,Z,E); bits = int8(randi([0 1],K,32));
    enc = nrLDPCEncode(bits,bg); tx = double(enc(1:E,:));
    v = 10^(-2/10); llr = 2*(1-2*tx+sqrt(v)*randn(E,32))/v;
    soft = nrLDPCDecode([llr;zeros(N-E,32)],bg,5,...
        'Algorithm','Normalized min-sum','ScalingFactor',0.75,...
        'Termination','early','DecisionType','soft','OutputFormat','whole');
    for f = 1:32
        x = soft(1:P+E,f);
        selected = mwbf_selected_frame(x,H);
        sweep = mwbf_sweep_frame(x,H,[0 0.25 0.5 1]);
        assert(isequal(selected,sweep(:,[1 10 4])))
    end
end
fprintf('Selected MWBF modes match the validated exhaustive sweep.\n');
end
