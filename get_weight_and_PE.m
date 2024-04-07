function [AB,min_d,Pe,Ad] = get_weight_and_PE(pc_params,rp,L,snr_dB)
N=pc_params.N;
R=pc_params.R;
sigma = 1 / sqrt(2*R) * 10^(-100 / 20);
max_frozen_bit_index=max(rp.frozen_bits_indices);
info_bit_indices_bf_max_frozen_bit_index=rp.info_bits_indices(rp.info_bits_indices<max_frozen_bit_index);
l=length(info_bit_indices_bf_max_frozen_bit_index);
A=zeros(1,N+1);
B=zeros(1,N+1);

%% 这些是Polar码译码需要的参数

x = zeros(pc_params.N,1);
bpsk = 1 - 2 * x;
noise = randn(N, 1);
y = bpsk + sigma * noise;
llr = 2 / sigma^2 * y;

d = pc_SCL_decoder_part(pc_params,rp, llr, L, max_frozen_bit_index)';
d=d(:,1:l);

for i = 1:size(d,1)
    info_bit_bin=d(i,:);

    u=zeros(1,max_frozen_bit_index);
    u(info_bit_indices_bf_max_frozen_bit_index)=info_bit_bin;
    [AA,BB]=CalcA(N,u);
    A=A+AA;
    B=B+BB;
end
AB=A+B;
%% 计算区
snrsnr=10^(snr_dB/10);
d=find(AB>0);
min_d=d(2)-1;
Ad=AB(d(2));
Pe=Ad*qfunc(sqrt(2*min_d*R*snrsnr));
end

