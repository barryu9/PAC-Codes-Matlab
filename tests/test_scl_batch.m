function test_scl_batch
% Regression checks for CRC selection, independent columns and PAC counters.
root = fileparts(fileparts(mfilename('fullpath')));
old_path = path;
old_rng = rng;
restore_path = onCleanup(@() path(old_path)); %#ok<NASGU>
restore_rng = onCleanup(@() rng(old_rng)); %#ok<NASGU>
addpath(genpath(fullfile(root, 'Codes')));
rng(314159, 'twister');
kernel = [1 0; 1 1];
gen = [1 0 1 1 0 1 1];
N = 32;
K = 12;
B = 5;
data = [zeros(K,1), ones(K,1), randi([0,1],K,B-2)];
cases = 0;
for crc = [0, 4, 6]
    rp = rp_RM_Polar(N, K + crc, 3);
    pac = pac_init(N, K, crc, kernel, gen);
    pc = pc_init(N, K, crc, kernel);
    x = pac_encode(pac,rp,data);
    y = PC_encode(pc,rp,data);
    for list = [1 4]
        for noisy = [false true]
            if noisy
                a = 1-2*x + 1.5*randn(N,B);
                b = 1-2*y + 1.5*randn(N,B);
            else
                a = 30*(1-2*x);
                b = 30*(1-2*y);
            end
            [dec,counts] = pac_SCL_decoder(pac,rp,a,list);
            polar = PC_SCL_decoder(pc,rp,b,list);
            assert(isequal(size(dec),[K B]) && isequal(size(polar),[K B]));
            if ~noisy
                assert(isequal(dec,data) && isequal(polar,data));
            end
            P = 0; C = 0;
            for j = 1:B
                [one,c] = pac_SCL_decoder(pac,rp,a(:,j),list);
                assert(isequal(one,dec(:,j)));
                assert(isequal(PC_SCL_decoder(pc,rp,b(:,j),list),polar(:,j)));
                P = P + c.P; C = C + c.C;
            end
            assert(P > 0 && C > 0 && counts.P == P && counts.C == C);
            assert(isequal(pac_SCL_decoder(pac,rp,a,list),dec));
            cases = cases + 1;
        end
    end
end
% Equal path metrics used to overfill the list and exhaust the free slots.
ties = zeros(N, B);
for list = [1 3 4 8]
    pac_batch = pac_SCL_decoder(pac,rp,ties,list);
    pc_batch = PC_SCL_decoder(pc,rp,ties,list);
    assert(isequal(pac_batch,repmat(pac_SCL_decoder(pac,rp,ties(:,1),list),1,B)));
    assert(isequal(pc_batch,repmat(PC_SCL_decoder(pc,rp,ties(:,1),list),1,B)));
end
fprintf('SCL checks passed for %d configurations with %d columns each.\n',cases,B);
fprintf('Equal-metric checks passed for list sizes 1, 3, 4 and 8.\n');
end
