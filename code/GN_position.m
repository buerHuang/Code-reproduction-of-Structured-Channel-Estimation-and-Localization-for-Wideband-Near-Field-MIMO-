function [p_hat, gain] = GN_position(H_sum, delta, weight, k, p_start, p0, radius, N_GN)
% p_start 为迭代起点，搜索范围始终以 p0 为圆心。
% 各子载波共用一个复增益。消去增益后，残差最小等价于 |gain| 最大。
p_hat = p_start;
[gain, H_align, D] = estimate_gain(H_sum, delta, weight, k, p_hat);
N_sample = sum(weight)*length(k);

for i = 1:N_GN
    %% 路程对 x、y 的偏导数，每行对应一组阵元对
    dx = p_hat(1)./D;
    dy = (p_hat(2) + delta)./D;
    J = [dx, dy];

    %% Gauss-Newton 增量，去掉沿公共复增益方向的分量
    phase_mean = (weight.'*J)*sum(k)/N_sample;
    G = sum(k.^2) * (J.'*(weight.*J)) - N_sample*(phase_mean.'*phase_mean);
    G = abs(gain)^2 * G;
    residual = H_align - weight*gain;
    b = -imag(J.' * (residual*k.') * conj(gain));
    mu = max(1e-15, 1e-12*trace(G));
    step = (G + mu*eye(2)) \ b;
    if norm(step) < 1e-7
        break
    end

    %% 越界时先投影到圆周，再依次尝试整步、半步、四分之一步
    offset = p_hat + step - p0;
    if norm(offset) > radius
        step = p0 + radius*offset/norm(offset) - p_hat;
    end
    updated = false;
    for j = 0:8
        p = p_hat + step/2^j;
        if p(1) <= 0 || norm(p) < 3 || norm(p) > 40
            continue
        end
        [gain_new, H_new, D_new] = estimate_gain(H_sum, delta, weight, k, p);
        if abs(gain_new)^2 > abs(gain)^2
            p_hat = p;
            gain = gain_new;
            H_align = H_new;
            D = D_new;
            updated = true;
            break
        end
    end
    if ~updated
        break
    end
end
end

function [gain, H_align, D] = estimate_gain(H_sum, delta, weight, k, p)
% 先补偿每个阵元对的传播相位，再对阵元对和子载波取平均。
D = hypot(p(1), p(2) + delta);
H_align = H_sum .* exp(1j*D*k);
gain = mean(sum(H_align,1)/sum(weight));
end
