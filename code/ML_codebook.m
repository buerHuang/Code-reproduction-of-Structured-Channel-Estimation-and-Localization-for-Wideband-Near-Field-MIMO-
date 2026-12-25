function [A, p_list] = ML_codebook(Nt, Nr, delta, lambda_c)
% 图 5 的 ML 基线。分别对 sin(theta) 和 1/r 均匀采样。
sin_theta_list = linspace(-0.995, 0.995, 4*max(Nt,Nr)+1);
r_list = 1./linspace(1/40, 1/3, 13);
[sin_theta, r] = ndgrid(sin_theta_list, r_list);
x = r .* sqrt(1-sin_theta.^2);
y = r .* sin_theta;
p_list = [x(:).'; y(:).'];

D = hypot(p_list(1,:), p_list(2,:) + delta);
A = exp(-1j*2*pi/lambda_c * D);
end
