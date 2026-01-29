function [model0] = fix_default_bounds(model0)

% Find indices where lower bounds are non-zero negative numbers
indices = find(model0.lb < 0 & model0.lb ~= 0);

% Change those lower bounds to -1000
model0.lb(indices) = -1000;

% Optional: Display how many bounds were changed
fprintf('Changed %d lower bounds to -1000\n', length(indices));

%Find indices where upper bounds are non-zero positive numbers
indices = find(model0.ub > 0 & model0.lb ~= 0);

%Change thse upper bounds to 1000
model0.ub(indices) = 1000;

% Optional: Display how many bounds were changed
fprintf('Changed %d upper bounds to 1000\n', length(indices));
