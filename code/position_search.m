function p_start = position_search(H_sum, delta, k, p0, offset)
% 每列对应一个候选位置。对所有子载波做相干累加，取相关幅度最大的点。
p = p0 + offset;
D = hypot(p(1,:), p(2,:) + delta);

% 子载波等间隔，相邻子载波的相位差为 (k(2)-k(1))*D。
phase = exp(1j*k(1)*D);
phase_step = exp(1j*(k(2)-k(1))*D);
corr = zeros(size(p,2), 1);
for i = 1:length(k)
    corr = corr + phase.' * H_sum(:,i);
    phase = phase .* phase_step;
end
[~, index] = max(abs(corr));
p_start = p(:,index);
end
