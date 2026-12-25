function [CRB_theta, CRB_r, PEB] = CRB_position(p, delta, weight, k, noise_var)
% 估计参数依次为 x，y，复增益的实部和虚部。真实复增益为 1。
D = hypot(p(1), p(2)+delta);
A = exp(-1j*D*k);
dA_dx = -1j*(p(1)./D) .* (A.*k);
dA_dy = -1j*((p(2)+delta)./D) .* (A.*k);

% 用每条对角线的阵元对数加权，得到完整阵列的 Fisher 信息矩阵。
J = [dA_dx(:), dA_dy(:), A(:), 1j*A(:)];
W = repmat(weight, length(k), 1);
F = 2/noise_var * real(J' * (W.*J));
C = F \ eye(4);
C_xy = C(1:2,1:2);

% 从直角坐标变换到极坐标，返回与 RMSE 同量纲的下界。
r = norm(p);
grad_theta = [-p(2), p(1)]/r^2;
grad_r = p.'/r;
CRB_theta = sqrt(grad_theta*C_xy*grad_theta.');
CRB_r = sqrt(grad_r*C_xy*grad_r.');
PEB = sqrt(trace(C_xy));
end
