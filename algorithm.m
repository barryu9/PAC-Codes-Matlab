addpath(genpath('Codes/'))
N = 256;
k = 128;
crc_length = 0;

F_N=[1 0;1 1];
gen = [1 0 1 1 0 1 1];

pac_params = pac_init(N,k,crc_length,F_N,gen);
pc_params = pc_init(N,k,crc_length,F_N);
dsnr_dB = 3;
L=50000;

rp = rp_RM_Polar(N,k + crc_length,dsnr_dB);
mask_i=zeros(k,3);
mask_i(:,1)=rp.info_bits_indices';
mask_i(:,2)=rp.rw(rp.info_bits_indices);
min_w=min(mask_i(:,2));
mask_i(:,3)=rp.channel_params(rp.info_bits_indices);
mask_i=mask_i(mask_i(:,2)==min_w,:);
[~,sorted_indices]=sort(mask_i(:,3),"ascend");
mask_i=mask_i(sorted_indices,:);


mask_f=zeros(N-k,3);
mask_f(:,1)=rp.frozen_bits_indices';
mask_f(:,2)=rp.rw(rp.frozen_bits_indices);
mask_f(:,3)=rp.channel_params(rp.frozen_bits_indices);
mask_f=mask_f(mask_f(:,2)>=min_w,:);
[~,sorted_indices]=sort(mask_f(:,3),"descend");
mask_f=mask_f(sorted_indices,:);


info_bit_indices_to_be_replaced = mask_i(1:end,1);
info_bit_indices_to_replace = mask_f(:,1);
%% 先算出初始的数据
opt_rp=rp;
% opt_rp=rp_modify(rp,[91,93,102,103,106,143],[173,179,203,213,226,233]);
tic
[AB,min_d,Pe,Admin] = get_weight_and_PE(pc_params,opt_rp,L,5);
TUB_score=qfuncinv(Pe)^2;
Pc= 1-prod(1-opt_rp.pe(opt_rp.info_bits_indices));
CR_score=qfuncinv(Pc)^2;
% CR_score=0
toc
opt_score=TUB_score+CR_score;
disp(['dmin=' num2str(min_d) ' TUB_Score=' num2str(TUB_score) ' CR_Score=' num2str(CR_score) ' total_Score=' num2str(TUB_score+CR_score) ' Admin=' num2str(Admin)]);

%%  开始穷举
for i=1:length(info_bit_indices_to_replace)
    temp_score=zeros(1,length(info_bit_indices_to_be_replaced));
    for j=1:length(info_bit_indices_to_be_replaced)
        disp(['[Opt_Score=' num2str(opt_score) '] now trying ' num2str(info_bit_indices_to_replace(i)) '->' num2str(info_bit_indices_to_be_replaced(j))]);
        temp_rp=rp_modify(opt_rp,info_bit_indices_to_replace(i),info_bit_indices_to_be_replaced(j));
        [AB,min_d,Pe,Admin] = get_weight_and_PE(pc_params,temp_rp,L,5);

        TUB_score=qfuncinv(Pe)^2;
        Pc= 1-prod(1-temp_rp.pe(temp_rp.info_bits_indices));
        CR_score=qfuncinv(Pc)^2;
        temp_score(j)=TUB_score+CR_score;
        disp(['dmin=' num2str(min_d) ' TUB_Score=' num2str(TUB_score) ' CR_Score=' num2str(CR_score) ' total_Score=' num2str(TUB_score+CR_score) ' Admin=' num2str(Admin)]);

    end
    [max_temp_score,max_temp_score_index]=max(temp_score);
    if(max_temp_score>opt_score)
        opt_score=max_temp_score;
        opt_rp = rp_modify(opt_rp,info_bit_indices_to_replace(i),info_bit_indices_to_be_replaced(max_temp_score_index));
        disp(['▲ Replace ' num2str(info_bit_indices_to_replace(i)) '->' num2str(info_bit_indices_to_be_replaced(max_temp_score_index)) ' and now opt_Score=' num2str(opt_score)]);
        info_bit_indices_to_be_replaced(max_temp_score_index)=info_bit_indices_to_replace(i);

    else
        disp(['▲ ' num2str(info_bit_indices_to_replace(i)) ' not found better']);
    end

end
