function [p0, theta_hat, r_hat] = FrFT_estimation(Z, d, lambda_c, chirp, alpha, N_fft)
% 每根接收天线对应一条发射阵列快拍。各列并行做 FFT，逐阶次保留谱峰。
[Nr, Nt] = size(Z);
peak = zeros(1, Nr);
alpha_hat = zeros(1, Nr);
nu_hat = zeros(1, Nr);

%% 分数域聚焦，式 (35)~(38)
for i = 1:length(alpha)
    Y = fft(Z.' .* chirp(:,i), N_fft, 1)/sqrt(Nt);
    [value, index] = max(abs(Y), [], 1);
    nu = (index-1)/N_fft;
    nu(nu >= 0.5) = nu(nu >= 0.5) - 1;

    update = value > peak;
    peak(update) = value(update);
    alpha_hat(update) = alpha(i);
    nu_hat(update) = nu(update);
end

%% 由阶次估计二次相位，由峰位估计一次相位
% 式 (36) 给出 nu = u/(Nt*sin(phi))。FFT 从 n=0 开始，物理阵列以中心为原点。
% 按式 (4) 的传播相位，发射阵列的一次项为 +k_c*d*sin(theta)。
k_c = 2*pi/lambda_c;
beta = -pi/Nt * cot(alpha_hat*pi/2);
omega = 2*pi*nu_hat + (Nt-1)*beta;
omega = mod(omega+pi, 2*pi) - pi;
theta_hat = asin(omega/(k_c*d));
r_hat = k_c*d^2 * cos(theta_hat).^2 ./ (2*abs(beta));

%% 各接收阵元分别推算阵列中心，再取平均，式 (43)~(44)
yr = ((0:Nr-1) - (Nr-1)/2)*d;
x_hat = r_hat .* cos(theta_hat);
y_hat = r_hat .* sin(theta_hat) - yr;
p0 = [mean(x_hat); mean(y_hat)];
end
