function offset = position_grid(N_search, radius)
% 以 FrFT 初值为圆心生成 N_search 个候选点，包含圆心。
validateattributes(N_search, {'numeric'}, {'scalar','integer','positive','finite'});
if N_search == 1
    offset = [0; 0];
    return
end

% 先取离圆心最近的格点
L = ceil(sqrt(N_search/pi)) + 1;
[x, y] = ndgrid(-L:L, -L:L);
r2 = x.^2 + y.^2;
r2_list = sort(r2(:));
r2_max = r2_list(N_search);
pick = r2 < r2_max;

% 最外圈的等距离格点按极角均匀选取，补足所需数量
edge = find(r2 == r2_max);
[~, order] = sort(atan2(y(edge), x(edge)));
N_left = N_search - nnz(pick);
index = 1 + floor((0:N_left-1)*length(edge)/N_left);
pick(edge(order(index))) = true;

step = radius/sqrt(r2_max);
offset = step * [x(pick).'; y(pick).'];
end
