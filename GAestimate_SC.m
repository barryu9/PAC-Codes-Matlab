function [Pe_estimated_1,Pe_estimated_2,M_info]=GAestimate_SC(N,K,snr,info_bits)

R=K/N;
sigma_cc = 1/sqrt(2 * R) * 10^(-snr/20);%信道噪声功率
% sigma_des=1/sqrt(2 * R) * 10^(-design_snr/20);%信道设计噪声功率

% [~,channel_ordered] = construct_polar_code_GA(N,sigma_des,p);%用设计信噪比选取信息比特位
% info_bits = sort(channel_ordered(1 : K), 'ascend');

[L,~] =  GA(sigma_cc, N);%再用实际信噪比估计BLER

M_info=L(info_bits);
Pc=qfunc(sqrt(M_info/2));
Pe_estimated_1=1-prod(1-Pc);%上界
Pe_estimated_2=sum(Pc);%准确
end
