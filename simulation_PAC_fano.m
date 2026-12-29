clc
clear
project_root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(project_root, 'Codes')));

N = 512;
k = 256;
crc_length = 0;

F_N=[1 0;1 1];
gen = [1 0 1 1 0 1 1];

pac_params = pac_init(N,k,crc_length,F_N,gen);

dsnr_dB = 3;
rp = rp_GA(N,k+crc_length,dsnr_dB);
% rp = rp_modify(rp,[91,93,102,103,106,143,150],[173,179,203,213,226,233,241]);
% rp = rp_modify(rp,[106],[241]);

snr_dB = [4.75];

min_block_num = 10000; %首先保证仿真次数达到min_block_num;
min_error_num = 5; % 其次保证仿真出现的分组错误数达到min_error_num；
max_block_num = 1000000; 
max_error_num = 100; % 最后保证仿真次数不大于max_block_num 或 仿真错误数不大于max_error_num；
waiting_for_next_error = true; %如果为真，则以上所有条件都跳出后，再等待一个错误发生再结束仿真。


frame_errors_count=zeros(1,length(snr_dB));
bit_errors_count=zeros(1,length(snr_dB));
total_operation_count_C=zeros(1,length(snr_dB));
total_operation_count_P=zeros(1,length(snr_dB));
total_operation_count=zeros(1,length(snr_dB));
n_iter = zeros(1,length(snr_dB));

update_frequency = 1; %命令行输出的频率
batchsize = 100; % 一次仿真多少个batch


Delta = 1;

global operation_count_C;
global operation_count_P;

for i=1:length(snr_dB)
    sigma = 1/sqrt(2 * pac_params.R) * 10^(-snr_dB(i)/20);
    elapsetime_total = 0;
    fprintf("Now Running SNR(dB)=%f\n",snr_dB(i))
    ii = 0;
    error_flag = 0;
    while 1
        tic;
        ii = ii+1;
        operation_count_C=0;
        operation_count_P=0;
        % 自适应仿真次数，优先保证达到最小仿真分组数(min_block_num)
        % 如果错误个数大于max_error_num则直接结束

        if ii < min_block_num/batchsize
        elseif frame_errors_count(i) < min_error_num
        elseif ii <= max_block_num/batchsize && frame_errors_count(i) < max_error_num
        elseif waiting_for_next_error==true
            if error_flag==0
                error_flag=1;
            elseif error_flag>=2
                fprintf("%.2fdB@%i, Block Error(s):%i, BLER=%.2e; Bit Error(s):%i, BER=%.2e; %.2f bk/s, avg_operation=%.2f, simulation completed\n",...
                    snr_dB(i),ii*batchsize,frame_errors_count(i),frame_errors_count(i)/n_iter(i),bit_errors_count(i),bit_errors_count(i)/(n_iter(i)*k),...
                    1/elapsetime_average,total_operation_count(i)/n_iter(i))
                break;
            end
        else
            fprintf("%.2fdB@%i, Block Error(s):%i, BLER=%.2e; Bit Error(s):%i, BER=%.2e; %.2f bk/s, avg_operation=%.2f, simulation completed\n",...
                snr_dB(i),ii*batchsize,frame_errors_count(i),frame_errors_count(i)/n_iter(i),bit_errors_count(i),bit_errors_count(i)/(n_iter(i)*k),...
                1/elapsetime_average,total_operation_count(i)/n_iter(i))
            break;
        end


        d = double(rand(k,batchsize)>0.5);
        x = pac_encode(pac_params,rp,d);
        bpsk = 1 - 2 * x;
        noise = randn(N, batchsize);
        y = bpsk + sigma * noise;
        llr = 2/sigma^2*y;
        d_esti = pac_fano_decoder(pac_params,rp,llr,Delta);
        errs=sum(d~=d_esti);
        n_iter(i)=n_iter(i)+batchsize;
        frame_errors_count(i)=frame_errors_count(i)+sum(errs>0);
        bit_errors_count(i)=bit_errors_count(i)+sum(errs);
        total_operation_count_C(i)=total_operation_count_C(i)+operation_count_C;
        total_operation_count_P(i)=total_operation_count_P(i)+operation_count_P;
        total_operation_count(i)=total_operation_count_C(i)+total_operation_count_P(i);

        update_mod = mod(ii,update_frequency);
        elapsetime_total=elapsetime_total+toc;
        elapsetime_average = elapsetime_total/n_iter(i);

        if error_flag==1
            error_flag=error_flag+sum(errs>0);
        end

        if(update_mod==0)
            if error_flag==1
                fprintf("%.2fdB@%i, Block Error(s):%i, BLER=%.2e; Bit Error(s):%i, BER=%.2e; %.2f bk/s, avg_operation=%.2f, waiting for next error\n",...
                    snr_dB(i),ii*batchsize,frame_errors_count(i),frame_errors_count(i)/n_iter(i),bit_errors_count(i),bit_errors_count(i)/(n_iter(i)*k),...
                    1/elapsetime_average,total_operation_count(i)/n_iter(i))
            elseif error_flag>=1
                fprintf("%.2fdB@%i, Block Error(s):%i, BLER=%.2e; Bit Error(s):%i, BER=%.2e; %.2f bk/s, avg_operation=%.2f, simulation completed\n",...
                    snr_dB(i),ii*batchsize,frame_errors_count(i),frame_errors_count(i)/n_iter(i),bit_errors_count(i),bit_errors_count(i)/(n_iter(i)*k),...
                    1/elapsetime_average,total_operation_count(i)/n_iter(i))
            elseif(ii<=max_block_num/batchsize)
                fprintf("%.2fdB@%i, Block Error(s):%i, BLER=%.2e; Bit Error(s):%i, BER=%.2e; %.2f bk/s, avg_operation=%.2f, %s remaining\n",...
                    snr_dB(i),ii*batchsize,frame_errors_count(i),frame_errors_count(i)/n_iter(i),bit_errors_count(i),bit_errors_count(i)/(n_iter(i)*k),...
                    1/elapsetime_average, total_operation_count(i)/n_iter(i),string(seconds(elapsetime_average*batchsize*(max_block_num/batchsize-ii)),"hh:mm:ss"))

            else
                fprintf("%.2fdB@%i, Block Error(s):%i, BLER=%.2e; Bit Error(s):%i, BER=%.2e; %.2f bk/s, avg_operation=%.2f, waiting for %i errors\n",...
                    snr_dB(i),ii*batchsize,frame_errors_count(i),frame_errors_count(i)/n_iter(i),bit_errors_count(i),bit_errors_count(i)/(n_iter(i)*k),...
                    1/elapsetime_average,total_operation_count(i)/n_iter(i),min_error_num)

            end
        end        

    end

    FER=frame_errors_count./n_iter;
    BER=bit_errors_count./(n_iter.*k);

end

result_dir = fullfile(project_root, 'results');
if ~isfolder(result_dir), mkdir(result_dir); end
save(fullfile(result_dir, ['PAC_', datestr(datetime('now'),'yyyy-mm-dd-HH-MM-SS'), '.mat']))

figure;
semilogy(snr_dB,FER,'-o','LineWidth',1);
grid on;



