clc; clear;

%% Inputs (as in coursework)

input_maxGTOW_lbf = 610000;
input_noOfPassengers = 360;
input_additionalCargoLoad_lbf = 19500;
input_operatingEmptyWeight_lbf = 242000;
input_wingspan_ft = 205;
input_noOfEngines = 2;

input_cruiseSpeed_mach = 0.83;
input_cruiseAltitude_ft = 35000;
input_cruiseRange_nmi = 6500;
input_takeoffDistanceMaxTOW_ft = 8500; % Sea level, hot day
input_landingDistance_ft = 6500; % 50% reverse thrust, sea level, standard day
input_CD0 = 0.019;
input_k = 0.0334;

% These are fuel load fractions, NOT GTOW!
input_startOfCruiseFuelLoad = 0.92;
input_endOfCruiseFuelLoad = 0.15;
input_landingFuelLoad = 0.11;

input_startOfClimbGTOWFraction = 0.95; % fraction of GTOW, NOT fuel load!

input_takeoffGradient_deg = 4;
input_topOfCruiseClimbRate_ms = 3;
input_topOfCruiseClimbGTOWFraction = 0.90; % fraction of GTOW, NOT fuel load!

input_CLmax = 2.3;
input_velocityRatio = 1.2;
input_takeoffFrictionCoefficient = 0.07;
input_takeoffSpeed_mach = 0.2;
input_takeoffRotationTime_s = 3;
input_takeoffAdditionalDragCoefficient = 0.11;

input_landingFrictionCoefficient = 0.2;
input_landingAdditionalDragCoefficient = 0.16;
input_landingReverseThrustLapse = -0.5;
input_landingFreeRollTime_s = 2.5;
input_landingLiftCoefficientSafetyFactor = 0.85;
input_landingSpeed_mach = 0.13;

input_engineOutClimbThrustLapse = 0.5;
input_throttleRatio = 1.07;

% Limits to plot until
wingLoadingLimit = 20000;
thrustLoadingLimit = 1.6;

%% Unit Conversions

% Constants
g = 9.80665; % m/s
seaLevelDensity = 1.225; % kg/m^3
seaLevelStdPressure = 101325; % Pa
seaLevelStdTemp = 288.15; % K
airSpecHeatRatio = 1.4;
R = 287;

% Conversion Factors
singlePassengerMass = 83.3; % kg, following 2022 EASA report
lbf2newton = 4.44822;
ft2m = 0.3048;

% lbf to N to kg
maxGTOW_kg = (input_maxGTOW_lbf*lbf2newton)/g;
additionalCargoLoad_kg = (input_additionalCargoLoad_lbf*lbf2newton)/g;
operatingEmptyMass_kg = (input_operatingEmptyWeight_lbf*lbf2newton)/g;

% nmi to m
cruiseRange_m = input_cruiseRange_nmi * 1852;

% ft to m
wingspan_m = input_wingspan_ft * ft2m;
cruiseAltitude_m = input_cruiseAltitude_ft * ft2m;
takeoffDistanceMaxTOW_m = input_takeoffDistanceMaxTOW_ft * ft2m;
landingDistance_m = input_landingDistance_ft * ft2m;

% deg to rad
minClimbAngle = deg2rad(input_takeoffGradient_deg);

%% Mass Calculations

% Total passenger mass
passengerMass_kg = singlePassengerMass * input_noOfPassengers;

% Max fuel mass
maxFuelMass_kg = maxGTOW_kg - operatingEmptyMass_kg - additionalCargoLoad_kg - passengerMass_kg;

% Start of climb
totalMassStartOfClimb_kg = maxGTOW_kg * input_startOfClimbGTOWFraction;

% Start of cruise
fuelMassStartOfCruise_kg = maxFuelMass_kg * input_startOfCruiseFuelLoad;
totalMassStartOfCruise_kg = operatingEmptyMass_kg + passengerMass_kg + additionalCargoLoad_kg + fuelMassStartOfCruise_kg;

% During cruise (climb rate at top of cruise constraint)
totalMassTopOfCruiseClimb_kg = maxGTOW_kg * input_topOfCruiseClimbGTOWFraction;

% End of cruise
fuelMassEndOfCruise_kg = maxFuelMass_kg * input_endOfCruiseFuelLoad;
totalMassEndOfCruise_kg = operatingEmptyMass_kg + passengerMass_kg + additionalCargoLoad_kg + fuelMassEndOfCruise_kg;

% Landing
fuelMassLanding_kg = maxFuelMass_kg * input_landingFuelLoad;
totalMassLanding_kg = operatingEmptyMass_kg + passengerMass_kg + additionalCargoLoad_kg + fuelMassLanding_kg;

totalMassLanding_kg/maxGTOW_kg

%% Constraint 1 (Takeoff)

% Atmospheric properties
constraint_takeoff_altitude_m = 0; % Sea level
constraint_takeoff_temperatureRatio = getISAvalue(constraint_takeoff_altitude_m, 'TempRatio_HotDay');
constraint_takeoff_pressureRatio = getISAvalue(constraint_takeoff_altitude_m, 'PressureRatio');
constraint_takeoff_densityRatio = constraint_takeoff_pressureRatio/constraint_takeoff_temperatureRatio;
constraint_takeoff_density = constraint_takeoff_densityRatio*seaLevelDensity;

% Aircraft coefficients
constraint_takeoff_weightFraction = 1; % at GTOW
constraint_takeoff_liftCoefficient = input_CLmax/(input_velocityRatio^2);
constraint_takeoff_dragCoefficient = input_CD0 + input_k*(constraint_takeoff_liftCoefficient^2);
constraint_takeoff_dragFactor = constraint_takeoff_dragCoefficient - (input_takeoffFrictionCoefficient*constraint_takeoff_liftCoefficient) + input_takeoffAdditionalDragCoefficient;

constraint_takeoff_theta0 = constraint_takeoff_temperatureRatio*(1 + 0.5*(airSpecHeatRatio-1)*(input_takeoffSpeed_mach^2));
constraint_takeoff_delta0 = constraint_takeoff_pressureRatio*(1 + 0.5*(airSpecHeatRatio-1)*input_takeoffSpeed_mach^2)^(airSpecHeatRatio/(airSpecHeatRatio-1));

% Thrust lapse for high-bypass turbofan engine
if constraint_takeoff_theta0 > input_throttleRatio
    constraint_takeoff_thrustLapse = constraint_takeoff_delta0*(1-0.49*sqrt(input_takeoffSpeed_mach)-3*(constraint_takeoff_theta0-input_throttleRatio)/(1.5+input_takeoffSpeed_mach));
else
    constraint_takeoff_thrustLapse = constraint_takeoff_delta0*(1-0.49*sqrt(input_takeoffSpeed_mach));
end

constraint_takeoff_thrustLoading = linspace(0.2,thrustLoadingLimit);

constraint_takeoff_a = zeros(1, length(constraint_takeoff_thrustLoading));
constraint_takeoff_wingLoading = zeros(1, length(constraint_takeoff_thrustLoading));

for i = 1:length(constraint_takeoff_thrustLoading)

    constraint_takeoff_a(i) = -(constraint_takeoff_weightFraction/(constraint_takeoff_density*g*constraint_takeoff_dragFactor)) * ...
        log(1 - (constraint_takeoff_dragFactor) / ...
        (((constraint_takeoff_thrustLapse/constraint_takeoff_weightFraction)*constraint_takeoff_thrustLoading(i) - ...
        input_takeoffFrictionCoefficient) * (input_CLmax/input_velocityRatio^2)));
end

constraint_takeoff_b = input_takeoffRotationTime_s*input_velocityRatio*sqrt((2*constraint_takeoff_weightFraction)/(constraint_takeoff_density*input_CLmax));
constraint_takeoff_c = -takeoffDistanceMaxTOW_m;

for i = 1:length(constraint_takeoff_thrustLoading)
    constraint_takeoff_wingLoading(i) = ((-constraint_takeoff_b+sqrt(constraint_takeoff_b^2-4.*constraint_takeoff_a(i)*constraint_takeoff_c))/(2.*constraint_takeoff_a(i)))^2;
end

%% Constraint 2 (Cruise)

% Atmospheric properties
constraint_cruise_temperatureRatio = getISAvalue(cruiseAltitude_m, 'TempRatio_StdDay');
constraint_cruise_pressureRatio = getISAvalue(cruiseAltitude_m, 'PressureRatio');
constraint_cruise_densityRatio = constraint_cruise_pressureRatio/constraint_cruise_temperatureRatio;
constraint_cruise_density = constraint_cruise_densityRatio*seaLevelDensity;
constraint_cruise_staticTemp = constraint_cruise_temperatureRatio * seaLevelStdTemp;

constraint_cruise_cruiseSpeed_ms = input_cruiseSpeed_mach * sqrt(airSpecHeatRatio * R * constraint_cruise_staticTemp);
constraint_cruise_dynPressure = 0.5 * constraint_cruise_density * constraint_cruise_cruiseSpeed_ms^2;
constraint_cruise_theta0 = constraint_cruise_temperatureRatio*(1 + 0.5*(airSpecHeatRatio-1)*(input_cruiseSpeed_mach^2));
constraint_cruise_delta0 = constraint_cruise_pressureRatio*(1 + 0.5*(airSpecHeatRatio-1)*input_cruiseSpeed_mach^2)^(airSpecHeatRatio/(airSpecHeatRatio-1));

constraint_cruise_weightFraction = totalMassStartOfCruise_kg/maxGTOW_kg;

% Thrust lapse for high-bypass turbofan engine
if constraint_cruise_theta0 > input_throttleRatio
    constraint_cruise_thrustLapse = constraint_cruise_delta0*(1-0.49*sqrt(input_cruiseSpeed_mach)-3*(constraint_cruise_theta0-input_throttleRatio)/(1.5+input_cruiseSpeed_mach));
else
    constraint_cruise_thrustLapse = constraint_cruise_delta0*(1-0.49*sqrt(input_cruiseSpeed_mach));
end

constraint_cruise_wingLoading = linspace(200,wingLoadingLimit);
constraint_cruise_thrustLoading = zeros(1, length(constraint_cruise_wingLoading));

for i = 1:length(constraint_cruise_wingLoading)
    constraint_cruise_thrustLoading(i) = (constraint_cruise_weightFraction/constraint_cruise_thrustLapse) * (input_k * (constraint_cruise_weightFraction/constraint_cruise_dynPressure) * constraint_cruise_wingLoading(i) + (constraint_cruise_dynPressure*input_CD0)/(constraint_cruise_weightFraction*constraint_cruise_wingLoading(i)));
end

%% Constraint 3 (Cruise Ceiling)

% Atmospheric properties
constraint_ceiling_temperatureRatio = getISAvalue(cruiseAltitude_m, 'TempRatio_StdDay');
constraint_ceiling_pressureRatio = getISAvalue(cruiseAltitude_m, 'PressureRatio');
constraint_ceiling_densityRatio = constraint_ceiling_pressureRatio/constraint_ceiling_temperatureRatio;
constraint_ceiling_density = constraint_ceiling_densityRatio*seaLevelDensity;
constraint_ceiling_staticTemp = constraint_ceiling_temperatureRatio * seaLevelStdTemp;

constraint_ceiling_cruiseSpeed_ms = input_cruiseSpeed_mach * sqrt(airSpecHeatRatio * R * constraint_ceiling_staticTemp);
constraint_ceiling_dynPressure = 0.5 * constraint_ceiling_density * constraint_ceiling_cruiseSpeed_ms^2;
constraint_ceiling_theta0 = constraint_ceiling_temperatureRatio*(1 + 0.5*(airSpecHeatRatio-1)*(input_cruiseSpeed_mach^2));
constraint_ceiling_delta0 = constraint_ceiling_pressureRatio*(1 + 0.5*(airSpecHeatRatio-1)*input_cruiseSpeed_mach^2)^(airSpecHeatRatio/(airSpecHeatRatio-1));

constraint_ceiling_weightFraction = input_topOfCruiseClimbGTOWFraction;

% Thrust lapse for high-bypass turbofan engine
if constraint_ceiling_theta0 > input_throttleRatio
    constraint_ceiling_thrustLapse = constraint_ceiling_delta0*(1-0.49*sqrt(input_cruiseSpeed_mach)-3*(constraint_ceiling_theta0-input_throttleRatio)/(1.5+input_cruiseSpeed_mach));
else
    constraint_ceiling_thrustLapse = constraint_ceiling_delta0*(1-0.49*sqrt(input_cruiseSpeed_mach));
end

constraint_ceiling_wingLoading = linspace(200,wingLoadingLimit);
constraint_ceiling_thrustLoading = zeros(1, length(constraint_ceiling_wingLoading));

for i = 1:length(constraint_ceiling_wingLoading)
    constraint_ceiling_thrustLoading(i) = (constraint_ceiling_weightFraction/constraint_ceiling_thrustLapse) * (input_k * (constraint_ceiling_weightFraction/constraint_ceiling_dynPressure) * constraint_ceiling_wingLoading(i) + (constraint_ceiling_dynPressure*input_CD0)/(constraint_ceiling_weightFraction*constraint_ceiling_wingLoading(i)) + input_topOfCruiseClimbRate_ms/constraint_ceiling_cruiseSpeed_ms);
end

%% Constraint 4 (2-engine and 1-engine climb)

constraint_climb_altitude_m = 0; % assumed sea level

% Atmospheric properties
constraint_climb_temperatureRatio = getISAvalue(constraint_climb_altitude_m, 'TempRatio_StdDay');
constraint_climb_pressureRatio = getISAvalue(constraint_climb_altitude_m, 'PressureRatio');
constraint_climb_densityRatio = constraint_climb_pressureRatio/constraint_climb_temperatureRatio;
constraint_climb_density = constraint_climb_densityRatio*seaLevelDensity;
constraint_climb_staticTemp = constraint_climb_temperatureRatio * seaLevelStdTemp;

% Aircrat properties
constraint_climb_cL = input_CLmax/(input_velocityRatio^2);
constraint_climb_cD = input_CD0 + input_k*(constraint_climb_cL^2);
constraint_climb_weightFraction = input_startOfClimbGTOWFraction;

constraint_climb_wingLoading = linspace(800,wingLoadingLimit);
constraint_climb_thrustLoading = zeros(1, length(constraint_climb_wingLoading));
constraint_engineOutClimb_thrustLoading = zeros(1, length(constraint_climb_wingLoading));

constraint_climb_V = zeros(1, length(constraint_climb_wingLoading));
constraint_climb_dynPressure = zeros(1, length(constraint_climb_wingLoading));
constraint_climb_machNo = zeros(1, length(constraint_climb_wingLoading));
constraint_climb_delta0 = zeros(1, length(constraint_climb_wingLoading));
constraint_climb_theta0 = zeros(1, length(constraint_climb_wingLoading));
constraint_climb_thrustLapse = zeros(1, length(constraint_climb_wingLoading));
constraint_climb_thrustLapseRedcued = zeros(1, length(constraint_climb_wingLoading));

for i = 1:length(constraint_climb_wingLoading)

    constraint_climb_V(i) = sqrt(constraint_climb_wingLoading(i) * (2 * constraint_climb_weightFraction * input_velocityRatio^2)/(constraint_climb_density * input_CLmax));
    constraint_climb_dynPressure(i) = 0.5 * constraint_climb_density * constraint_climb_V(i)^2;
    constraint_climb_machNo(i) = constraint_climb_V(i)/(sqrt(airSpecHeatRatio * R * constraint_climb_staticTemp));
    constraint_climb_delta0(i) = constraint_climb_pressureRatio*(1 + 0.5*(airSpecHeatRatio-1)*constraint_climb_machNo(i)^2)^(airSpecHeatRatio/(airSpecHeatRatio-1));
    constraint_climb_theta0(i) = constraint_climb_temperatureRatio*(1 + 0.5*(airSpecHeatRatio-1)*(constraint_climb_machNo(i)^2));

    if constraint_climb_theta0(i) > input_throttleRatio
        constraint_climb_thrustLapse(i) = constraint_climb_delta0(i) * (1 - 0.49 * sqrt(constraint_climb_machNo(i)) - 3 * (constraint_climb_theta0(i) - input_throttleRatio)/(1.5 + constraint_climb_machNo(i)));
    else
        constraint_climb_thrustLapse(i) = constraint_climb_delta0(i) * (1 - 0.49 * sqrt(constraint_climb_machNo(i)));
    end

    constraint_climb_thrustLapseRedcued(i) = constraint_climb_thrustLapse(i)*input_engineOutClimbThrustLapse;
    
    constraint_climb_thrustLoading(i) = (constraint_climb_weightFraction/constraint_climb_thrustLapse(i)) * (input_k * (constraint_climb_weightFraction/constraint_climb_dynPressure(i)) * constraint_climb_wingLoading(i) + (constraint_climb_dynPressure(i)  * input_CD0)/(constraint_climb_weightFraction * constraint_climb_wingLoading(i)) + sin(minClimbAngle));
    constraint_engineOutClimb_thrustLoading (i) = (constraint_climb_weightFraction/constraint_climb_thrustLapseRedcued(i)) * (input_k * (constraint_climb_weightFraction/constraint_climb_dynPressure(i)) * constraint_climb_wingLoading(i) + (constraint_climb_dynPressure(i)  * input_CD0)/(constraint_climb_weightFraction * constraint_climb_wingLoading(i)) + sin(minClimbAngle));
end

%% Constraint 5 (Landing)

constraint_landing_altitude_m = 0; % assumed sea level

% Atmospheric properties
constraint_landing_temperatureRatio = getISAvalue(constraint_landing_altitude_m, 'TempRatio_StdDay');
constraint_landing_pressureRatio = getISAvalue(constraint_landing_altitude_m, 'PressureRatio');
constraint_landing_densityRatio = constraint_landing_pressureRatio/constraint_landing_temperatureRatio;
constraint_landing_density = constraint_landing_densityRatio*seaLevelDensity;
constraint_landing_staticTemp = constraint_landing_temperatureRatio * seaLevelStdTemp;

% Aircraft properties
constraint_landing_liftCoefficient = (input_CLmax*input_landingLiftCoefficientSafetyFactor)/(input_velocityRatio^2);
constraint_landing_dragCoefficient = input_CD0 + input_k*(constraint_landing_liftCoefficient^2);
constraint_landing_dragFactor = constraint_landing_dragCoefficient - (input_landingFrictionCoefficient*constraint_landing_liftCoefficient) + input_landingAdditionalDragCoefficient;
constraint_landing_weightFraction = totalMassLanding_kg/maxGTOW_kg;
constraint_landing_weightFractionFullyLaden = 1;

constraint_landing_theta0 = constraint_landing_temperatureRatio*(1 + 0.5*(airSpecHeatRatio-1)*(input_landingSpeed_mach^2));
constraint_landing_delta0 = constraint_landing_pressureRatio*(1 + 0.5*(airSpecHeatRatio-1)*input_landingSpeed_mach^2)^(airSpecHeatRatio/(airSpecHeatRatio-1));

% Quadratic coefficients
constraint_landing_b = input_landingFreeRollTime_s * input_velocityRatio * sqrt((2 * constraint_landing_weightFraction)/(constraint_landing_density * input_CLmax));
constraint_landing_b_fullyLaden = input_landingFreeRollTime_s * input_velocityRatio * sqrt((2 * constraint_landing_weightFractionFullyLaden)/(constraint_landing_density * input_CLmax));
constraint_landing_c = -landingDistance_m;

% Thrust reverser lapse
constraint_landing_thrustLapse = 0; % no reverser
constraint_landing_reverseThrustLapse = input_landingReverseThrustLapse; % full reverser

constraint_landing_thrustLoading = linspace(0.2,thrustLoadingLimit);
constraint_landing_wingLoading = zeros(1, length(constraint_landing_thrustLoading));
constraint_landingFullyLaden_wingLoading = zeros(1, length(constraint_landing_thrustLoading));
constraint_landing_a = zeros(1, length(constraint_landing_thrustLoading));
constraint_landing_a_fullyLaden = zeros(1, length(constraint_landing_thrustLoading));

for i = 1:length(constraint_landing_thrustLoading)

    % Quadratic coefficients
    constraint_landing_a(i) = (constraint_landing_weightFraction/(constraint_landing_density * g * constraint_landing_dragFactor)) * log(1-(constraint_landing_dragFactor)/(((constraint_landing_reverseThrustLapse/constraint_landing_weightFraction)* constraint_landing_thrustLoading(i) - input_landingFrictionCoefficient) * (input_CLmax/input_velocityRatio^2)));
    constraint_landing_a_fullyLaden(i) = (constraint_landing_weightFractionFullyLaden/(constraint_landing_density * g * constraint_landing_dragFactor)) * log(1-(constraint_landing_dragFactor)/(((constraint_landing_reverseThrustLapse/constraint_landing_weightFractionFullyLaden) * constraint_landing_thrustLoading(i) - input_landingFrictionCoefficient) * (input_CLmax/input_velocityRatio^2)));
    
    constraint_landing_wingLoading(i) = ((-constraint_landing_b + sqrt(constraint_landing_b^2 - 4 * constraint_landing_a(i) * constraint_landing_c))/(2 * constraint_landing_a(i)))^2;
    constraint_landingFullyLaden_wingLoading(i) = ((-constraint_landing_b_fullyLaden + sqrt(constraint_landing_b_fullyLaden^2 - 4 * constraint_landing_a_fullyLaden(i) * constraint_landing_c))/(2 * constraint_landing_a_fullyLaden(i)))^2;
    
end

%% Design Point incl. reference data for existing aircraft

dp_nep = [5830/1000, 0.3225];
%dp_nep = [5150/1000, 0.3225];

% Existing aircraft design points - citations included in report
dp_a350_900 = [(265000*g/362)/1000, (2*374500)/(265000*g)]; % Airbus A350-900
dp_b787_10 = [(260400*g/377)/1000, (2*340000)/(260400*g)]; % Boeing 787-10
dp_a330_900neo = [(251000*g/372)/1000, (2*324000)/(251000*g)]; % Airbus A330-900neo
dp_b777_200ER = [(297550*g/427.8)/1000, (2*417000)/(297550*g)]; % Boeing 777-200ER
dp_b777_300ER = [(351533*g/436.8)/1000, (2*513000)/(351533*g)]; % Boeing 777-300ER
dp_a350_1000 = [(322000*g/464.3)/1000, (2*431500)/(322000*g)]; % Airbus A350-1000
dp_b787_9 = [(259200*g/377)/1000, (2*320000)/(259200*g)]; % Boeing 787-9
dp_a330_300 = [(242000*g/362)/1000, (2*316300)/(242000*g)]; % Airbus A330-300

%% Plotting

% Fig 1 - Design Point & Constraints
figure(1);
fontname(gca,"Times New Roman")
hold on;
grid on;

% Constraints
plot(constraint_takeoff_wingLoading/1000, constraint_takeoff_thrustLoading, 'k-');
plot(constraint_cruise_wingLoading/1000, constraint_cruise_thrustLoading, 'k--');
plot(constraint_ceiling_wingLoading/1000, constraint_ceiling_thrustLoading, 'k-.');
plot(constraint_climb_wingLoading/1000, constraint_climb_thrustLoading, 'r');
plot(constraint_climb_wingLoading/1000, constraint_engineOutClimb_thrustLoading, 'r--');
plot(constraint_landing_wingLoading/1000, constraint_landing_thrustLoading, 'b');
plot(constraint_landingFullyLaden_wingLoading/1000, constraint_landing_thrustLoading, 'b--');

% NEP DP
scatter(dp_nep(1), dp_nep(2), 200, 'kx', 'LineWidth', 1.2);
text(dp_nep(1)-1.1, dp_nep(2)+0.07, 'Design Point','Color','k','FontName',"Times New Roman");

legend("Take-off", "Cruise", "Cruise ceiling climb rate", "Take-off climb", "Take-off climb (engine out)", "Landing", "Landing (fully laden)")
xlabel('W_{TO}/S (kN/m^2)', Interpreter='tex');
ylabel('T_{SL}/W_{TO}', Interpreter='tex');
xlim([0,wingLoadingLimit/1000]);
ylim([0,thrustLoadingLimit]);
set(gcf,'position',[470 240 1000*0.8 600*0.8]);
hold off;

% Fig 2 - Comparison to other aircraft
figure(2);
fontname(gca,"Times New Roman")
hold on;
grid on;

% Constraints
plot(constraint_takeoff_wingLoading/1000, constraint_takeoff_thrustLoading, 'k-');
plot(constraint_cruise_wingLoading/1000, constraint_cruise_thrustLoading, 'k--');
plot(constraint_ceiling_wingLoading/1000, constraint_ceiling_thrustLoading, 'k-.');
plot(constraint_climb_wingLoading/1000, constraint_climb_thrustLoading, 'r');
plot(constraint_climb_wingLoading/1000, constraint_engineOutClimb_thrustLoading, 'r--');
plot(constraint_landing_wingLoading/1000, constraint_landing_thrustLoading, 'b');
plot(constraint_landingFullyLaden_wingLoading/1000, constraint_landing_thrustLoading, 'b--');

% Aircraft DPs
scatter(dp_nep(1), dp_nep(2),100,'rx','LineWidth',1.2); text(dp_nep(1)-0.17, dp_nep(2)+0.004, 'NEP','Color','r','FontName',"Times New Roman"); % NEP
scatter(dp_a350_900(1), dp_a350_900(2),'k'); text(dp_a350_900(1)+0.05, dp_a350_900(2)-0, 'A350-900','FontName',"Times New Roman"); % A350-900
scatter(dp_b787_10(1), dp_b787_10(2),'k'); text(dp_b787_10(1)+0.05, dp_b787_10(2)+0, '787-10','FontName',"Times New Roman"); % 787-10
scatter(dp_a330_900neo(1), dp_a330_900neo(2),'k'); text(dp_a330_900neo(1)+0.025, dp_a330_900neo(2)-0.004, 'A330-900neo','FontName',"Times New Roman"); % A330-900neo
scatter(dp_b777_200ER(1), dp_b777_200ER(2),'k'); text(dp_b777_200ER(1)-0.44, dp_b777_200ER(2)-0.003, '777-200ER','FontName',"Times New Roman"); % 777-200ER
scatter(dp_b777_300ER(1), dp_b777_300ER(2),'k'); text(dp_b777_300ER(1)+0.05, dp_b777_300ER(2)+0, '777-300ER','FontName',"Times New Roman"); % 777-300ER
scatter(dp_a350_1000(1), dp_a350_1000(2),'k'); text(dp_a350_1000(1)+0.05, dp_a350_1000(2)+0.001, 'A350-1000','FontName',"Times New Roman"); % A350-1000
scatter(dp_b787_9(1), dp_b787_9(2),'k'); text(dp_b787_9(1)+0.05, dp_b787_9(2)-0.001, '787-9','FontName',"Times New Roman"); % 787-9
scatter(dp_a330_300(1), dp_a330_300(2),'k'); text(dp_a330_300(1)-0.39, dp_a330_300(2)-0.003, 'A330-300','FontName',"Times New Roman"); % A330-300

legend("Take-off", "Cruise", "Cruise ceiling climb rate", "Take-off climb", "Take-off climb (engine out)", "Landing", "Landing (fully laden)")
xlabel('W_{TO}/S (kN/m^2)', Interpreter='tex');
ylabel('T_{SL}/W_{TO}', Interpreter='tex');
xlim([4.5,8.5]);
ylim([0.2,0.35]);
set(gcf,'position',[470 240 1000*0.8 600*0.8]);
hold off;

%% Numerical results

% Wing area
dp_wingArea = (maxGTOW_kg*g)/(1000*dp_nep(1));
fprintf('Wing area S = %.1f m^2\n', dp_wingArea);

% Thrust
dp_seaLevelThrustTotal = dp_nep(2) * (maxGTOW_kg*g);
fprintf('Total sea level thrust = %.1f kN\n', dp_seaLevelThrustTotal/1e3);
fprintf('Per engine sea level thrust = %.1f kN\n', dp_seaLevelThrustTotal/2e3);

% AR
dp_aspectRatio = wingspan_m^2/dp_wingArea;
fprintf('Aspect ratio AR = %.2f\n', dp_aspectRatio);

dp_wingLoading_Pa = dp_nep(1) * 1000; % convert kN/m^2 to Pa

% Lift-to-drag ratio at start of cruise
cruise_liftCoefficient = (totalMassStartOfCruise_kg * g) / (constraint_cruise_dynPressure * dp_wingArea);
cruise_dragCoefficient = input_CD0 + input_k * cruise_liftCoefficient^2;
cruise_liftDragRatio = cruise_liftCoefficient / cruise_dragCoefficient;

% Cruise drag = cruise thrust (steady level flight)
dp_startOfCruiseThrustTotal = (totalMassStartOfCruise_kg * g) / cruise_liftDragRatio;

fprintf('L/D at start of cruise = %.2f\n', cruise_liftDragRatio);
fprintf('Total cruise thrust = %.1f kN\n', dp_startOfCruiseThrustTotal / 1e3);
fprintf('Per engine cruise thrust = %.1f kN\n', dp_startOfCruiseThrustTotal / 2e3);

% Specific fuel consumption
dp_sfc = (constraint_cruise_cruiseSpeed_ms * cruise_liftDragRatio) / (g * cruiseRange_m) * log(totalMassStartOfCruise_kg / totalMassEndOfCruise_kg);
fprintf('Thrust specific fuel consumption sfc = %.4e kg/Ns\n', dp_sfc);

% --- Template: Section 1 missing outputs ---

% Thrust lapse at cruise (theta0 * delta0 form — taken from cruise constraint)
fprintf('Thrust lapse alpha:               %.4f\n', constraint_cruise_thrustLapse);

% Weight fractions
fprintf('Weight fraction (start cruise):   %.4f\n', totalMassStartOfCruise_kg / maxGTOW_kg);
fprintf('Weight fraction (end cruise):     %.4f\n', totalMassEndOfCruise_kg / maxGTOW_kg);

% Aerodynamic coefficients at cruise
fprintf('Lift coefficient CL:              %.4f\n', cruise_liftCoefficient);
fprintf('Drag coefficient CD:              %.6f\n', cruise_dragCoefficient);
fprintf('Lift-to-drag ratio L/D:           %.4f\n', cruise_liftDragRatio);