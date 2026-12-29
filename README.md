# PAC-Codes-Matlab

[English](README.en.md)

用 MATLAB 构造、编码和译码 PAC 码与 Polar 码。可以用短帧检查译码结果，也可以运行蒙特卡洛仿真，比较不同信噪比下的误块率和误比特率。

## 快速验证

在仓库根目录启动 MATLAB。下面的例子使用长度 32、12 位信息和 4 位 CRC 的 PAC 码，对三列无噪声输入做列表译码。已在 Windows 下使用 MATLAB R2025a 验证。

```matlab
addpath(genpath(fullfile(pwd, 'Codes')));
N = 32; K = 12; crc = 4; L = 4;
params = pac_init(N, K, crc, [1 0; 1 1], [1 0 1 1 0 1 1]);
rp = rp_RM_Polar(N, K + crc, 3);
data = [zeros(K,1), ones(K,1), mod((1:K)',2)];
x = pac_encode(params, rp, data);
llr = 30 * (1 - 2*x);
[decoded, counts] = pac_SCL_decoder(params, rp, llr, L);
assert(isequal(decoded, data));
disp(counts)
```

每列代表一帧，正 LLR 表示比特 0 更可能。第一个输出为 K × B 的信息比特矩阵，B 为帧数。第二个输出可省略。`counts.P` 和 `counts.C` 分别统计本次调用的 LLR 更新与部分和组合次数，不包括排序和复制。

## 仓库结构

| 目录或入口 | 用途 |
|---|---|
| [Codes/PAC Codes](Codes/PAC%20Codes) | 卷积预编码、PAC 编码、SCL 与 Fano 译码 |
| [Codes/Polar Codes](Codes/Polar%20Codes) | Polar 码初始化、编码与列表译码 |
| [码构造](Codes/Public/Code%20Constructions) | GA、BEC、RM-Polar 和 CRC 工具 |
| [simulation_PAC.m](simulation_PAC.m) | PAC 列表译码仿真 |
| [simulation_PAC_fano.m](simulation_PAC_fano.m) | PAC 顺序译码及复杂度统计 |
| [simulation_Polar.m](simulation_Polar.m) | Polar 列表译码仿真 |
| [PPV Bound](PPV%20Bound) | 有限码长界的计算示例 |

运行完整仿真前，请先查看入口脚本中的码长、信噪比、帧数和错误数限制。默认实验可能运行较久。脚本会把结果写入本地 `results/`。修改码长时应同步核对手工调整的信息位下标。

## 回归测试

```matlab
addpath('tests');
test_scl_batch
```

测试使用固定随机种子，核对逐列与批量译码、带 CRC 与不带 CRC 的输出、运算统计，以及路径度量相同时的列表容量。测试不依赖历史实验文件。
