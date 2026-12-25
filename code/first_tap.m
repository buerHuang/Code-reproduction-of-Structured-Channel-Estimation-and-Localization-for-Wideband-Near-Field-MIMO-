function [Z, bin] = first_tap(H_LS, rho)
% 式 (30)~(31)，取能量达到峰值 rho 倍的最早时延抽头。
h = ifft(H_LS, [], 3);
energy = sum(abs(reshape(h, [], size(h,3))).^2, 1);
index = find(energy >= rho*max(energy), 1);
Z = h(:,:,index);
bin = index - 1;                   % 第一个抽头对应零时延
end
