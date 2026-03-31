function results = thermo_turbofanCycle(x, params)

    % Full thermodynamic cycle for a two-shaft turbofan at cruise conditions.
    % x = [pi_cHP, pi_cIP, To4, pi_fc, pi_fb, B], params = struct of fixed constants.
    
    %% Unpack design variables
    pi_cHP = x(1); % HP compressor pressure ratio (connected to HP turbine)
    pi_cIP = x(2); % IP compressor pressure ratio (connected to LP turbine and fan)
    To4 = x(3); % Turbine entry temperature
    pi_fc = x(4); % Core fan pressure ratio
    pi_fb = x(5); % Bypass fan pressure ratio
    B = x(6); % Bypass ratio
    
    %% Station 0 - Freestream
    
    % Ambient conditions
    T0 =  288.15 * getISAvalue(params.cruiseAltitude, 'TempRatio_StdDay');
    V0 = params.cruiseMach * sqrt(params.air_specHeatRatio * params.air_R * T0);
    p0 = 101325 * getISAvalue(params.cruiseAltitude, 'PressureRatio');
    
    %% Station 2 - Fan inlet (intake exit)

    % Total temperature at fan inlet
    To2 = T0 + (V0^2)/(2*params.air_specHeat_constPressure);

    % Intake pressure recovery factor
    pi_d = ((1 + (((params.air_specHeatRatio-1)/2)*(params.isentropicEfficiency_intake)*(params.cruiseMach^2)))...
    / (1 + ((params.air_specHeatRatio-1)/2)*(params.cruiseMach^2))) ...
        ^(params.air_specHeatRatio/(params.air_specHeatRatio-1));

    po0 = p0 * (1+((params.air_specHeatRatio-1)/2)*(params.cruiseMach^2))^(params.air_specHeatRatio/(params.air_specHeatRatio-1));
    po2 = pi_d * po0;
    

    %% Station 13 & 21 - Fan exit (bypass and core streams)
    
    % Stations 13 & 21 are NOT equivalent as pressure ratios are not generally equal
    po13 = po2 * pi_fb;
    po21 = po2 * pi_fc;

    % Total temperatures for both flow streams
    To13s = To2*pi_fb^((params.air_specHeatRatio-1)/params.air_specHeatRatio);
    To21s = To2*pi_fc^((params.air_specHeatRatio-1)/params.air_specHeatRatio);

    % Actual temperatures
    To13 = To2 + ((To13s - To2)/params.isentropicEfficiency_fan);
    To21 = To2 + ((To21s - To2)/params.isentropicEfficiency_fan);

    %% Bypass duct (Station 13 -> 19 inlet)

    % Pressure drop in bypass
    po19 = po13 * (1 - params.pressureDrop_bypass);
    
    % Critical pressure ratio
    po19_pcrit = 1/(((1-((1/params.isentropicEfficiency_exitNozzle)*((params.air_specHeatRatio-1)/(params.air_specHeatRatio+1))))^(params.air_specHeatRatio/(params.air_specHeatRatio-1))));
    
    % Ambient pressue ratio
    po19_p0 = po19/p0;

    % Exit nozzle condition
    if po19_p0 >= po19_pcrit

        % Choked flow exit conditions
        M19 = 1; % (sonic)
        p19 = po19/po19_pcrit;
        T19 = To13*(p19/po13)^((params.air_specHeatRatio-1)/params.air_specHeatRatio);
        V19 = M19*sqrt(params.air_specHeatRatio * params.air_R * T19);

    elseif po19_p0 < po19_pcrit

        % Unchoked flow exit conditions
        To19 = To13; % (adiabatic duct) TODO mention assumption in report
        p19 = p0; % (fully expanded)
        T19 = To19*(1-(params.isentropicEfficiency_exitNozzle)*(1-(p0/po19)^((params.air_specHeatRatio-1)/params.air_specHeatRatio)));
        V19 = sqrt(2*params.air_specHeat_constPressure*(To19-T19));

    else
        % Something's gone wrong, throw an error
        error('turbofanCycle:nozzleCondition', 'Bypass nozzle pressure ratio check failed — po19_p0 = %.4f, po19_pcrit = %.4f', po19_p0, po19_pcrit);
    end
    
    %% Station 25 - IP compressor exit
    
    % Pressure at exit
    po25 = po21 * pi_cIP;

    % Temperature ratio (compressor efficiency is polytropic)
    tau_cIP = pi_cIP^((params.air_specHeatRatio-1)/(params.air_specHeatRatio*params.polytropicEfficiency_compressor));
    To25 = To21 * tau_cIP;
    
    %% Station 3 - HP compressor exit

    % Pressure at exit
    po3 = po25 * pi_cHP;

    % Temperature ratio (compressor efficiency is polytropic)
    tau_cHP = pi_cHP^((params.air_specHeatRatio-1)/(params.air_specHeatRatio*params.polytropicEfficiency_compressor));
    To3 = To25 * tau_cHP;

    % Overall pressure ratio
    OPR = pi_fc * pi_cIP * pi_cHP;
    
    %% Station 4 - Combustor exit

    % Stagnation pressure loss in chamber
    po4 = po3*(1-params.pressureDrop_chamber);

    % Required fuel flow ratio
    f = ((params.postCombGas_specHeat_constPressure*To4)-(params.air_specHeat_constPressure*To3))/((params.fuel_calorificValue*params.thermalEfficiency_burner)-(params.postCombGas_specHeat_constPressure*To4));
    
    %% Station 45 - HP turbine exit

    % HP turbine powers HP compressor only
    To45 = To4 - (params.air_specHeat_constPressure/((1+f)*params.mechanicalEfficiency*params.postCombGas_specHeat_constPressure)) * (To3 - To25);
    
    % Temperature & pressure ratios (HP turbine efficiency is polytropic)
    tau_tHP = To45/To4;
    pi_tHP = tau_tHP^(params.postCombGas_specHeatRatio / (params.polytropicEfficiency_HPTurbine*(params.postCombGas_specHeatRatio-1)));
    po45 = po4 * pi_tHP;

    %% Station 5 - LP turbine exit
    
    % LP turbine powers IP compressor and fan
    % TODO revisit this if we have time - B shouldn't be fixed as an input variable, but is too highly coupled to solve with the amount of time I have left
    % TODO mention inaccuracy in report
    To5 = To45 - (params.air_specHeat_constPressure / ((1+f) * params.mechanicalEfficiency * params.postCombGas_specHeat_constPressure)) * ((To25 - To21) + (To21 - To2) + B*(To13 - To2));

    % Temperature & pressure ratios (LP turbine efficiency is polytropic)
    tau_tLP = To5/To45;
    pi_tLP = tau_tLP^(params.postCombGas_specHeatRatio / (params.polytropicEfficiency_LPTurbine*(params.postCombGas_specHeatRatio-1)));
    po5 = po45 * pi_tLP;

    %% Station 9 - Core nozzle exit

    % Critical pressure ratio
    po5_pcrit = 1/(((1-((1/params.isentropicEfficiency_exitNozzle)*((params.postCombGas_specHeatRatio-1)/(params.postCombGas_specHeatRatio+1))))^(params.postCombGas_specHeatRatio/(params.postCombGas_specHeatRatio-1))));

    % Ambient pressue ratio
    po5_p0 = po5/p0;

    % Exit nozzle condition
    if po5_p0 >= po5_pcrit

        % Choked flow exit conditions
        M9 = 1; % (sonic)
        p9 = po5/po5_pcrit;
        T9 = To5*(p9/po5)^((params.postCombGas_specHeatRatio-1)/params.postCombGas_specHeatRatio);
        V9 = M9*sqrt(params.postCombGas_specHeatRatio * params.postCombGas_R * T9);

    elseif po5_p0 < po5_pcrit

        % Unchoked flow exit conditions
        To9 = To5; % (adiabatic duct) TODO mention assumption in report
        p9 = p0; % (fully expanded)
        T9 = To9 * (1 - params.isentropicEfficiency_exitNozzle * (1 - (p0/po5)^((params.postCombGas_specHeatRatio-1)/params.postCombGas_specHeatRatio)));
        V9 = sqrt(2 * params.postCombGas_specHeat_constPressure * (To9 - T9));

    else
        % Something's gone wrong, throw an error
        error('turbofanCycle:nozzleCondition', 'Core nozzle pressure ratio check failed — po5_p0 = %.4f, po5_pcrit = %.4f', po5_p0, po5_pcrit);
    end
    
    %% Specific thrusts and SFC

    FsB = (B/(1+B))*(V19-V0) + (B/(1+B)*((params.air_R*T19)/(p19*V19)))*(p19-p0);
    FsC = (1/(1+B))*((1+f)*V9 - V0) + (1/(1+B))*(((1+f)*params.postCombGas_R*T9)/(p9*V9))*(p9-p0);
    Fs = FsB + FsC;
    sfc = f/((1+B)*Fs);
    
    %% Mass flow scaling

    mdot_total = params.cruiseThrust / Fs;
    mdot_core  = mdot_total / (1 + B);
    mdot_bypass = B * mdot_core;
    
    %% Fan inlet geometry (choked annulus method)

    % Critical static temperature and pressure at fan inlet
    T2_crit = To2 * (2/(params.air_specHeatRatio + 1));
    p2_crit = po2 * (2/(params.air_specHeatRatio + 1))^(params.air_specHeatRatio/(params.air_specHeatRatio - 1));
    
    % Sonic conditions
    V2_crit = sqrt(params.air_specHeatRatio * params.air_R * T2_crit);

    % Mass flow per unit area for choked empty annulus
    mdot_per_A_choked = (p2_crit / (params.air_R * T2_crit)) * V2_crit;
    
    % Actual mass flow per unit area is 88% of choked value TODO mention this
    mdot_per_A_actual = 0.88 * mdot_per_A_choked;

    % Fan annulus area and tip diameter
    A2 = mdot_total / mdot_per_A_actual;
    D_tip = sqrt(A2 / (pi/4 * (1 - params.fanHubTipDiameterRatio^2)));

    % Back-calculate M2 from continuity using fzero
    fanMachFun = @(M) (po2/(params.air_R * (To2/(1+(params.air_specHeatRatio-1)/2*M^2)))) ...
        * (M * sqrt(params.air_specHeatRatio*params.air_R*(To2/(1+(params.air_specHeatRatio-1)/2*M^2)))) ...
        * A2 - mdot_total;
    M2 = fzero(fanMachFun, 0.5);

    %% Exit nozzle geometry

    rho9 = p9 / (params.postCombGas_R * T9);
    A9 = ((1+f) * mdot_core) / (rho9 * V9);
    D9 = sqrt(4*A9/pi);
    
    % Bypass nozzle
    rho19 = p19 / (params.air_R * T19);
    A19 = mdot_bypass / (rho19 * V19);
    D19 = sqrt(4*A19/pi);
    
    %% Pack results
    results.SFC            = sfc;
    results.specificThrust = Fs;
    results.bypassRatio    = B;
    results.fuelAirRatio   = f;
    results.fanDiameter    = D_tip;
    results.velocityRatio  = V19/V9;
    results.OPR            = OPR;
    results.fanInletMach   = M2;
    results.mdot_total     = mdot_total;
    results.mdot_core      = mdot_core;
    results.mdot_bypass    = mdot_bypass;
    results.To45           = To45;
    results.po45           = po45;
    results.To5            = To5;
    results.po5            = po5;
    results.po5_pcrit      = po5_pcrit;
    results.V9             = V9;
    results.V19            = V19;
    results.D9             = D9;
    results.D19            = D19;
    results.A2             = A2;
    results.A9             = A9;
    results.A19            = A19;
    results.cruiseThrust   = params.cruiseThrust;
    
    % Ambient and inlet conditions
    results.Ta             = T0;
    results.pa             = p0;
    results.V0             = V0;
    results.To0            = To2;               % Total temperature at fan inlet (= freestream total, post intake)
    results.po0            = po0;               % Freestream total pressure
    results.po2            = po2;
    results.To2            = To2;
    
    % Bypass stream
    results.po13           = po13;
    results.To13           = To13;
    results.po19           = po19;
    results.p19            = p19;
    results.T19            = T19;
    
    % Core stream
    results.po21           = po21;              % IP compressor inlet (template calls this Po23)
    results.To21           = To21;              % IP compressor inlet (template calls this To23)
    results.po25           = po25;              % HP compressor inlet
    results.To25           = To25;
    results.po3            = po3;
    results.To3            = To3;
    results.po4            = po4;
    results.To4            = To4;
    results.p9             = p9;
    results.T9             = T9;
    
    % Po47/To47 - no IP turbine in this architecture, same as HP turbine exit
    results.po47           = po45;
    results.To47           = To45;

    % dTo constraint - required for single-stage turbine
    results.dTo            = To4 - To45;

    % Combined nozzle exit (template assumes single mixed nozzle)
    results.A_exit         = A9 + A19;
    results.D_exit         = D19;              % Outer diameter of bypass nozzle
    
    % Efficiencies
    eta_p = (Fs * V0) / (Fs * V0 + 0.5*((1/(1+B))*(1+f)*(V9-V0)^2 + (B/(1+B))*(V19-V0)^2));
    eta_th = (Fs * V0 + 0.5*((1/(1+B))*(1+f)*(V9-V0)^2 + (B/(1+B))*(V19-V0)^2)) / ...
             (f / (1+B) * params.fuel_calorificValue);
    eta_o  = eta_p * eta_th;
    
    results.eta_propulsive = eta_p;
    results.eta_thermal    = eta_th;
    results.eta_overall    = eta_o;

    results.FsB = FsB;
    results.FsC = FsC;
end