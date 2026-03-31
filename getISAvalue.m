function value = getISAvalue(altitude_m, parameter, filepath)
% getISAvalue - Fetches ISA table values with linear interpolation
%
% Inputs:
%   altitude_m  - Altitude in m
%   parameter    - String matching column header, e.g. 'TempRatio',
%                  'PressureRatio_StdDay', etc.
%   filepath     - Path to ISA table .csv (optional, defaults to 'ISA_table.csv')
%
% Output:
%   value        - Interpolated value at the requested altitude

    if nargin < 3
        filepath = 'ISA_table.csv';
    end

    % Read table
    T = readtable(filepath);

    % Check requested parameter exists
    if ~ismember(parameter, T.Properties.VariableNames)
        error('Parameter "%s" not found in ISA table. Available parameters: %s', parameter, strjoin(T.Properties.VariableNames, ', '));
    end

    % Check altitude is within bounds
    if altitude_m < T.Altitude_m(1) || altitude_m > T.Altitude_m(end)
        error('Altitude %.2f m is outside table range [%.1f, %.1f] m.', altitude_m, T.Altitude_m(1), T.Altitude_m(end));
    end

    % Interpolate
    value = interp1(T.Altitude_m, T.(parameter), altitude_m, 'linear');
end