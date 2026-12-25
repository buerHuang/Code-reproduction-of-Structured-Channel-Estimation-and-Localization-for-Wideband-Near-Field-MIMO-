clear;clc;
% 图 2  角度、距离和位置的均方根误差与理论下界
Nt = 64;
Nr = Nt;
K_list = [128, 256];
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
SNR_dB_list = 10:2:24;
SNR_len = length(SNR_dB_list);

%% 仿真
offset = position_grid(N_search, radius);
theta = atan2(p(2), p(1));
r = norm(p);
error_theta = zeros(SNR_len, N_iter, length(K_list));
error_r = zeros(SNR_len, N_iter, length(K_list));
error_p = zeros(SNR_len, N_iter, length(K_list));
CRB_theta = zeros(SNR_len, length(K_list));
CRB_r = zeros(SNR_len, length(K_list));
PEB = zeros(SNR_len, length(K_list));
t0 = clock;
for iK = 1:length(K_list)
    K = K_list(iK);
    f = fc + ((0:K-1) - (K-1)/2)*df;
    k = 2*pi*f/c;
    N_fft = 32*Nt;

    %% 近场信道及导频
    [H, delta, weight] = near_field_channel(Nt, Nr, d, k, p);
    Y = fft(H, [], 2)/sqrt(Nt);       % 等价于每个子载波的 H 右乘酉 DFT 矩阵
    [chirp, alpha] = FrFT_codebook(Nt, d, lambda_c, N_alpha);

    for idx = 1:SNR_len             % 并行仿真时可将 for 改为 parfor
        SNR_dB = SNR_dB_list(idx);
        rng(20261224 + Nt*10000 + K*10 + round(10*SNR_dB), 'twister');
        N0 = Nt*Nr/10^(SNR_dB/10);   % 单块导频接收总能量与 N0 之比为横轴 SNR
        fprintf('Nt = %d, K = %d, SNR = %g dB [%d/%d] | %.1f s\n', ...
            Nt, K, SNR_dB, idx, SNR_len, etime(clock,t0));

        [CRB_theta(idx,iK), CRB_r(idx,iK), PEB(idx,iK)] = ...
            CRB_position(p, delta, weight, k, N0/Q);

        for i_iter = 1:N_iter
            %% 对 Q 个导频块取平均，再做 LS 信道估计
            noise = sqrt(N0/(2*Q)) * (randn(size(Y)) + 1j*randn(size(Y)));
            H_LS = ifft(Y + noise, [], 2)*sqrt(Nt);
            Z = first_tap(H_LS, rho);

            %% FrFT 初估、候选位置搜索、Gauss-Newton 精化
            p0 = FrFT_estimation(Z, d, lambda_c, chirp, alpha, N_fft);
            H_sum = sum_diagonal(H_LS);
            p_start = position_search(H_sum, delta, k, p0, offset);
            p_hat = GN_position(H_sum, delta, weight, k, p_start, p0, radius, N_GN);

            theta_hat = atan2(p_hat(2), p_hat(1));
            error_theta(idx,i_iter,iK) = theta_hat - theta;
            error_r(idx,i_iter,iK) = norm(p_hat) - r;
            error_p(idx,i_iter,iK) = norm(p_hat - p);
        end
    end
end

%% 统计误差
RMSE_theta = reshape(sqrt(mean(error_theta.^2, 2)), SNR_len, []);
RMSE_r = reshape(sqrt(mean(error_r.^2, 2)), SNR_len, []);
RMSE_p = reshape(sqrt(mean(error_p.^2, 2)), SNR_len, []);
if ~isfolder('results'), mkdir('results'); end
save('results/Fig2.mat', 'SNR_dB_list', 'K_list', 'N_iter', 'N_search', 'radius', ...
    'RMSE_theta', 'RMSE_r', 'RMSE_p', 'CRB_theta', 'CRB_r', 'PEB', ...
    'error_theta', 'error_r', 'error_p');

%% 画图
load('results/Fig2.mat');
C = [0.10 0.28 0.71; 0.84 0.19 0.11];
marker = {'o','s'};
figure('Color','w','Units','pixels','Position',[100 100 560 420]);
bottom = 0.12;
gap = 0.026;
height = (0.977 - bottom - 2*gap)/3;
for i = 1:3
    y = bottom + (3-i)*(height+gap);
    axes('Units','normalized','Position',[0.10 y 0.875 height]);
    hold on; box on; grid on;
    if i == 1
        rmse = RMSE_theta;
        bound = CRB_theta;
        ylabel('Angle RMSE (rad)')
    elseif i == 2
        rmse = RMSE_r;
        bound = CRB_r;
        ylabel('Range RMSE (m)')
    else
        rmse = RMSE_p;
        bound = PEB;
        ylabel('Position RMSE (m)')
    end
    for iK = 1:length(K_list)
        plot(SNR_dB_list, rmse(:,iK), ['-' marker{iK}], 'Color', C(iK,:), ...
            'LineWidth', 1.6, 'MarkerFaceColor', 'w', 'MarkerSize', 6, ...
            'DisplayName', sprintf('RMSE, K = %d', K_list(iK)));
        plot(SNR_dB_list, bound(:,iK), ['--' marker{iK}], 'Color', C(iK,:), ...
            'LineWidth', 1.4, 'MarkerFaceColor', C(iK,:), 'MarkerSize', 4, ...
            'DisplayName', sprintf('Root CRB, K = %d', K_list(iK)));
    end
    set(gca, 'YScale','log', 'XTick',SNR_dB_list, 'FontName','Times New Roman', 'FontSize',10)
    xlim([min(SNR_dB_list)-0.4, max(SNR_dB_list)+0.4])
    ylim('padded')
    if i < 3
        set(gca,'XTickLabel',[])
    end
end
xlabel('SNR, E_{block}/N_0 (dB)')

lgd = legend('NumColumns',2,'Box','on','Color','w','FontSize',9);
lgd.ItemTokenSize = [18 10];
lgd.Units = 'normalized';
drawnow
lgd.Position(1:2) = [0.958-lgd.Position(3), 0.254];

if ~isfolder('figures'), mkdir('figures'); end
set(gcf,'Position',[100 100 560 420])
savefig(gcf, 'figures/Fig2.fig')
sz = [560 420]/get(groot,'ScreenPixelsPerInch');
set(gcf,'PaperUnits','inches','PaperSize',sz,'PaperPosition',[0 0 sz])
print(gcf, 'figures/Fig2.png', '-dpng', '-r96')
print(gcf, 'figures/Fig2.pdf', '-dpdf', '-painters')
