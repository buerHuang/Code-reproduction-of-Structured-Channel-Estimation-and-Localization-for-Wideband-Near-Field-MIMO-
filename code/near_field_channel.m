function [H, delta, weight] = near_field_channel(Nt, Nr, d, k, p)
% 基站位于原点，两条阵列平行于 y 轴。k 为各子载波的波数。
% H(m,n,i) 为第 i 个子载波上，第 n 个发射阵元到第 m 个接收阵元的信道。

% 同一条对角线上的阵元对具有相同的传播距离。
% delta 为收发阵元的相对偏移，weight 为每条对角线的阵元对数。
index = (1-Nt:Nr-1)';
delta = (index + (Nt-Nr)/2)*d;
weight = min(Nt, Nr-index) - max(1, 1-index) + 1;

D = hypot(p(1), p(2) + delta);
A = exp(-1j * D * k);
% 行号 m-n+Nt 对应偏移 (m-n)*d，两端阵列大小相同时中心对齐。
row = (1:Nr)' - (1:Nt) + Nt;
H = reshape(A(row(:),:), Nr, Nt, length(k));
end
