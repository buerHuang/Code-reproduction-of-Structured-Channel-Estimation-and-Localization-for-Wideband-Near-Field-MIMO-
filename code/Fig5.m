clear;clc;
% 图 5  不同阵列规模下的信道估计误差
Nt_list = [32, 64];
K = 128;
fc = 28e9;
c = 3e8;
df = 6.25e6;
lambda_c = c/fc;
d = lambda_c/2;
p = [8; 2];                       % 基站在原点，移动台坐标 (m)
Q = 16;                           % 正交 DFT 导频重复次数
rho = 0.5;                        % 时延抽头能量门限
N_alpha = 65;                     % FrFT 阶次数
N_search = 25;                    % 位置候选点总数，包含 FrFT 初值
radius = 0.25;                    % 搜索半径 (m)
N_GN = 12;                        % GN 最大迭代次数
N_iter = 150;                     % 每个信噪比的蒙特卡洛次数
SNR_dB_list = 10:2:26;
SNR_len = length(SNR_dB_list);

%% 仿真
offset = position_grid(N_search, radius);
nmse_FrFT = zeros(SNR_len, N_iter, length(Nt_list));
nmse_ML = zeros(SNR_len, N_iter, length(Nt_list));
t0 = clock;
for iNt = 1:length(Nt_list)
    Nt = Nt_list(iNt);
    Nr = Nt;
    f = fc + ((0:K-1) - (K-1)/2)*df;
    k = 2*pi*f/c;
    N_fft = 32*Nt;

    %% 近场信道及导频
    [H, delta, weight] = near_field_channel(Nt, Nr, d, k, p);
    Y = fft(H, [], 2)/sqrt(Nt);       % 等价于每个子载波的 H 右乘酉 DFT 矩阵
    [chirp, alpha] = FrFT_codebook(Nt, d, lambda_c, N_alpha);
    [A_ML, p_list] = ML_codebook(Nt, Nr, delta, lambda_c);
    H_power = sum(abs(H(:)).^2);

    for idx = 1:SNR_len             % 并行仿真时可将 for 改为 parfor
        SNR_dB = SNR_dB_list(idx);
        rng(20261224 + Nt*10000 + K*10 + round(10*SNR_dB), 'twister');
        N0 = Nt*Nr/10^(SNR_dB/10);   % 单块导频接收总能量与 N0 之比为横轴 SNR
        fprintf('Nt = %d, K = %d, SNR = %g dB [%d/%d] | %.1f s\n', ...
            Nt, K, SNR_dB, idx, SNR_len, etime(clock,t0));

        for i_iter = 1:N_iter
            %% 对 Q 个导频块取平均，再做 LS 信道估计
            noise = sqrt(N0/(2*Q)) * (randn(size(Y)) + 1j*randn(size(Y)));
            H_LS = ifft(Y + noise, [], 2)*sqrt(Nt);
            [Z, bin] = first_tap(H_LS, rho);

            %% FrFT 初估、候选位置搜索、Gauss-Newton 精化
            p0 = FrFT_estimation(Z, d, lambda_c, chirp, alpha, N_fft);
            H_sum = sum_diagonal(H_LS);
            p_start = position_search(H_sum, delta, k, p0, offset);
            [p_hat, gain] = GN_position(H_sum, delta, weight, k, p_start, p0, radius, N_GN);

            %% ML 基线独立搜索方向，以时延峰确定初始距离
            [~, index] = max(abs(A_ML' * sum_diagonal(Z)));
            direction = p_list(:,index)/norm(p_list(:,index));
            r_ML = min(40, max(3, bin*c/(K*df)));
            p_init = r_ML * direction;
            [p_ML, gain_ML] = GN_position(H_sum, delta, weight, k, p_init, p_init, Inf, N_GN);

            %% 用估计位置和复增益重构信道
            H_FrFT = gain * near_field_channel(Nt, Nr, d, k, p_hat);
            H_ML = gain_ML * near_field_channel(Nt, Nr, d, k, p_ML);
            nmse_FrFT(idx,i_iter,iNt) = sum(abs(H_FrFT(:) - H(:)).^2)/H_power;
            nmse_ML(idx,i_iter,iNt) = sum(abs(H_ML(:) - H(:)).^2)/H_power;
        end
    end
end

%% 统计误差
NMSE_FrFT = reshape(mean(nmse_FrFT, 2), SNR_len, []);
NMSE_ML = reshape(mean(nmse_ML, 2), SNR_len, []);
if ~isfolder('results'), mkdir('results'); end
save('results/Fig5.mat', 'SNR_dB_list', 'Nt_list', 'N_iter', 'N_search', 'radius', ...
    'NMSE_FrFT', 'NMSE_ML', 'nmse_FrFT', 'nmse_ML');

%% 画图
load('results/Fig5.mat');
C = [0.10 0.28 0.71; 0.84 0.19 0.11];
marker = {'o','s'};
figure('Color','w','Units','pixels','Position',[100 100 560 420]);
axes('Units','normalized','Position',[0.10 0.12 0.85 0.85]);
hold on; box on; grid on;
for iNt = 1:length(Nt_list)
    N = Nt_list(iNt);
    plot(SNR_dB_list, NMSE_FrFT(:,iNt), ['-' marker{iNt}], 'Color', C(iNt,:), ...
        'LineWidth', 1.4, 'MarkerFaceColor', 'w', 'MarkerSize', 5, ...
        'DisplayName', sprintf('FrFT + GN, %d \\times %d', N, N));
    plot(SNR_dB_list, NMSE_ML(:,iNt), ['--' marker{iNt}], 'Color', C(iNt,:), ...
        'LineWidth', 1.6, 'MarkerFaceColor', C(iNt,:), 'MarkerSize', 5, ...
        'MarkerIndices', iNt:2:length(SNR_dB_list), ...
        'DisplayName', sprintf('ML, %d \\times %d', N, N));
end
set(gca, 'YScale','log', 'XTick',SNR_dB_list, 'FontName','Times New Roman', 'FontSize',11)
xlim([min(SNR_dB_list)-0.4, max(SNR_dB_list)+0.4])
ylim('padded')
xlabel('SNR, E_{block}/N_0 (dB)')
ylabel('Channel NMSE')

lgd = legend('NumColumns',1,'Box','on','Color','w','FontSize',10);
lgd.ItemTokenSize = [18 10];
lgd.Units = 'normalized';
drawnow
lgd.Position(1:2) = [0.935-lgd.Position(3), 0.408];

if ~isfolder('figures'), mkdir('figures'); end
set(gcf,'Position',[100 100 560 420])
savefig(gcf, 'figures/Fig5.fig')
sz = [560 420]/get(groot,'ScreenPixelsPerInch');
set(gcf,'PaperUnits','inches','PaperSize',sz,'PaperPosition',[0 0 sz])
print(gcf, 'figures/Fig5.png', '-dpng', '-r96')
print(gcf, 'figures/Fig5.pdf', '-dpdf', '-painters')
