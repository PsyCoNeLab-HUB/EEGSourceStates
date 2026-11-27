function [Zu, names] = unit_covariates(U, Z, names)
%UNIT_COVARIATES Covariates of a comparison's units (comparison_units) from those of the recordings.
%   [Zu, names] = unit_covariates(U, Z, names) with Z the covariates of the
%   recordings (rows of the subject table, coded by covariate_matrix) and
%   names their names:
%   - group comparisons: the rows of the units (U.rows), unchanged;
%   - paired and change comparisons (two recordings per unit, U.row1 and
%     U.row0): a covariate with the same value in both recordings of every
%     unit where both have it (age, sex) enters as that value (the other
%     recording's when one is missing); one that differs (duration, data
%     kept, vigilance, a dose) enters as its difference, row1 - row0,
%     named '<name> (change)'. The value of a constant covariate leaves the
%     estimated mean change unchanged and can only reduce its noise; the
%     difference of a changing one adjusts the change for it.
if strcmp(U.kind, 'groups')
    Zu = Z(U.rows, :);
    return
end
Z1 = Z(U.row1, :);  Z0 = Z(U.row0, :);
Zu = Z1;
for j = 1:size(Z, 2)
    both = ~isnan(Z1(:, j)) & ~isnan(Z0(:, j));
    if isequal(Z1(both, j), Z0(both, j))
        miss = isnan(Z1(:, j));
        Zu(miss, j) = Z0(miss, j);
    else
        Zu(:, j) = Z1(:, j) - Z0(:, j);
        names{j} = [names{j} ' (change)'];
    end
end
end
