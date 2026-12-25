function H_sum = sum_diagonal(H)
% 每个子载波分别沿矩阵对角线求和，保留 m-n 相同的阵元对。
% 第 m 行、第 n 列的系数累加到第 m-n+Nt 行。

[Nr, Nt, K] = size(H);
H_sum = zeros(Nt+Nr-1, K);
for n = 1:Nt
    index = (1:Nr) - n + Nt;
    H_sum(index,:) = H_sum(index,:) + reshape(H(:,n,:), Nr, K);
end
end
