function [chirp, alpha] = FrFT_codebook(Nt, d, lambda_c, N_alpha)
% 按 cos(theta)^2/r 的范围确定分数阶次，式 (35)~(41)。
k_c = 2*pi/lambda_c;
beta_min = k_c*d^2/2 * (1/30);
beta_max = k_c*d^2/2 * (1/5);
alpha_min = 2/pi * atan(pi/(Nt*beta_max));
alpha_max = 2/pi * atan(pi/(Nt*beta_min));
alpha = linspace(alpha_min, alpha_max, N_alpha);

n = (0:Nt-1)';
chirp = exp(1j*pi/Nt * n.^2 * cot(alpha*pi/2));
end
