%% 0. PREVIOUS STESP AND SCENARIO SETTING

% Clear workspace, close all figures, and clear command window
clear all; close all; clc;

% Set default font sizes
set ( 0 , 'DefaultTextFontSize' , 18 );
set ( 0 , 'DefaultLineLineWidth' , 2 );
set ( 0 , 'DefaultTextInterpreter' , 'latex' );
set ( 0 , 'DefaultAxesFontSize' , 16 );

% Define the dimensions of the X and Y axes
parameters.xmin = 0;  parameters.xmax =  160;
parameters.ymin = -5; parameters.ymax =  5;

% Define the number of APs
parameters.numberOfAP = 10;

% Define the standard deviation for TDOA and AOA
parameters.sigmaTDOA = 0.5; % Sigma TDOA in [m]
parameters.sigmaAOA = deg2rad ( 3 ); % Sigma AOA in [rad]
parameters.sigmaDriving = 0.01;

%% 1. LOADING, ANALYSIS, AND VISUALIZATION OF THE DATA

% Select the data: Uncomment the data to be loaded and comment the rest
data = "tunnel_experiment_70kmh.mat";
%data = "tunnel_experiment_100kmh.mat";
%data = "tunnel_experiment_slalom.mat";

load(data);

% -------------------------------------------------------------------------

% 1.1 COMPUTE GENERAL USEFUL PARAMETERS

% Compute the global time
global_time = ground_truth ( 4 , : ) - ground_truth ( 4 , 1 );

% Get the sampling time vector
parameters.samplingTime = [ diff( global_time ) ];

% Get the number of samples/measurements for whole trajectory
parameters.numberOfSamples = size ( ground_truth , 2 );

% Get the reference AP for the given time
parameters.reference = meas_tdoa ( 10 , : );

% -------------------------------------------------------------------------

% 1.2 PLOT TIME DIFFERENCES OF ARRIVAL (TDOA)

% Create a figure
figure(1);

% Plot the TDOAs
plotTDOA ( parameters , global_time , meas_tdoa )
sgtitle ( 'TDOA Measurements' , 'FontSize' , 18 );

% -------------------------------------------------------------------------

% 1.3 PLOT LOCAL ANGLES OF ARRIVAL (AOA)

% Create a figure
figure(2);

% Plot the local AOAs
plotAOA ( parameters , global_time , meas_aoa )
sgtitle ( 'AOA Local Measurements' , 'FontSize' , 18 );

% -------------------------------------------------------------------------

% 1.4 PLOT GLOBAL ANGLES OF ARRIVAL (AOA)

% Compute the correction matrix
yaw_matrix = repmat ( APyaw' , 1 , size ( meas_aoa , 2 ) );
pitch_matrix = repmat ( APpitch' , 1 , size ( meas_aoa , 2 ) );
correction_matrix = vertcat ( yaw_matrix , pitch_matrix );

% Compute the global azimuth and elevation
global_meas_aoa = meas_aoa + correction_matrix;

% Create a figure
figure(3);

% Plot the global AOAs
plotAOA ( parameters , global_time , global_meas_aoa )
sgtitle ( 'AOA Global Measurements' , 'FontSize' , 18 );

% Convert the AOA measurements to radians
global_meas_aoa = deg2rad ( global_meas_aoa );

%% 2. LOCALIZATION OF THE VEHICLE: EXTENDED KALMAN FILTER (EKF)


% Select the type of measurements
% Uncomment the type to test and comment the rest
%TYPE = 'TDOA';
%TYPE = 'AOA';
TYPE = 'TDOA + AOA';

% Select the model according to the data:
%   - Near-Constant Velocity (NCV): 70 Km/h or 100 Km/h
%   - Near-Constant Position (NCP): Slalom
switch data
    case 'tunnel_experiment_slalom.mat'
        
        switch TYPE
            case 'TDOA'
                MODEL = 'NCP';
            case 'AOA'
                MODEL = 'NCV';
            case 'TDOA + AOA'
                MODEL = 'NCV';
        end

    otherwise
        MODEL = 'NCV';
end

% -------------------------------------------------------------------------

% 2.1 INITIALIZE VECTORS/MATRICES

% Note: The initialization vector

switch MODEL
    
    case 'NCP'
        
        % Initialization state vector [u_x, u_y]
        UE_init = [ 150 , 0 ];
        UE_init_COV = diag ( [ 10^2 , 10^2 ] );
    
    case 'NCV'
        
        % Initialization state vector [u_x, u_y, v_x, v_y]

        switch data
            case 'tunnel_experiment_70kmh.mat'
                UE_init = [ 0 , 0 , 0 , 0 ];
            case 'tunnel_experiment_100kmh.mat'
                UE_init = [ 170 , 0 , 0 , 0 ];
            case 'tunnel_experiment_slalom.mat'
                UE_init = [ 150 , 0 , 0 , 0 ];
        end
        
        UE_init_COV = diag ( [ 10^2 , 10^2 , 300^2 , 300^2 ] );

end

x = UE_init';
P = UE_init_COV;

% -------------------------------------------------------------------------

% 2.2 EXTENDED KALMAN FILTER
    
[x_hat, P_hat] = algorithmEKF ( parameters , x , P , TYPE , MODEL , meas_tdoa , global_meas_aoa , AP );

% -------------------------------------------------------------------------

% 2.3 PLOT REAL AND ESTIMATED TRAJECTORIES

% Create a figure
figure(4);

% Create a figure
plotTrajectories( parameters , AP(1:2,:) , ground_truth(1:2,:) , x_hat(1:2,:) , TYPE );

% -------------------------------------------------------------------------

% 2.4 COMPUTE THE ERROR AND CUMULATIVE ERROR FOR ALL POINTS IN THE PATH

% Calculate the error for each pair of positions (row-wise)
err_ekf = sqrt ( sum ( ( ground_truth(1:2,:) - x_hat(1:2,:) ).^2, 1 ) );

mse_ekf =  round ( ( 1 / parameters.numberOfSamples ) * ( sum ( err_ekf.^2 ) ) , 2 );

figure(5);

plot (1 : parameters.numberOfSamples, err_ekf , 'b-' , 'MarkerSize' , 10 );
grid on
legend( ['MSE = ', num2str(mse_ekf)], 'location' , 'northeast' );
title(['EKF Error - ', TYPE] , 'Fontsize' , 18 , 'Margin' , 10 );
xlabel( 'Sample' ); 
ylabel( 'Error [m]' );

%% 2. ADDITIONAL PLOTS

% -------------------------------------------------------------------------

% 2.6 PLOT OF THE X AND Y POSITION AND VELOCITIES AS FUNCTION OF TIME

figure(6);

switch MODEL
    
    case 'NCV'
        
        subplot(3, 1, 1);
        plot(global_time, x_hat(1, :));
        xlabel( 'Time [s]' );
        ylabel( 'X Pos. [m]' );
        title('Estimated X Position');
        grid on;

        subplot(3, 1, 2);
        plot(global_time, x_hat(2, :));
        xlabel('Time [s]');
        ylabel('Y Pos. [m]');
        title('Estimated Y Position');
        grid on;

        subplot(3, 1, 3);
        plot(global_time, 3.6*sqrt(x_hat(3, :).^2 + x_hat(4, :).^2));
        xlabel('Time [s]');
        ylabel('Speed [Km/h]');
        title('Estimated Speed');
        grid on;
    
    case 'NCP'

        subplot(2, 1, 1);
        plot(global_time, x_hat(1, :));
        xlabel( 'Time [s]' );
        ylabel( 'X Pos. [m]' );
        title('Estimated X Position');
        grid on;
            
        subplot(2, 1, 2);
        plot(global_time, x_hat(2, :));
        xlabel('Time [s]');
        ylabel('Y Pos. [m]');
        title('Estimated Y Position');
        grid on;

end

% -------------------------------------------------------------------------

% 2.7 DYNAMIC PLOT OF THE TRAJECTORIES

for time = 1 : parameters.numberOfSamples
    
    figure(7);
    plot( AP(1,:) , AP(2,:) , '^' , 'MarkerSize', 10 , 'MarkerEdgeColor' , [ 0.64 , 0.08 , 0.18 ] , 'MarkerFaceColor' , [ 0.64 , 0.08 , 0.18 ] )
    hold on;
    plot( ground_truth(1,:) , ground_truth(2,:) , 'o','MarkerSize',10,'MarkerEdgeColor',[0.30,0.75,0.93],'MarkerFaceColor',[0.30,0.75,0.93] );
    plot( ground_truth(1,time) , ground_truth(2,time) , 'o','MarkerSize',10,'MarkerEdgeColor',[0.30,0.75,0.93],'MarkerFaceColor',[0.50,0,0] );
    plot( x_hat(1,1:time) , x_hat(2,1:time) , 'r-' , 'MarkerSize' , 10 );
    plotCovariance( P_hat(1:2,1:2,time)  , x_hat(1,time) , x_hat(2,time)  , 3 , 'Update');
    
    % Define the axes limits for the figure
    xlim( [-15 185] ) , ylim( [-20 20] )
    
    % Add title, axes labels, and legend
    title ( ['Trajectories - ', TYPE, ' - Time: ', num2str(global_time(time)), ' s'] , 'FontSize' , 18 , 'Margin' , 10 );
    xlabel( 'X [m]' ); 
    ylabel( 'Y [m]' );
    legend( 'AP' , 'True Trajectory' , 'True Current Position', 'EKF Estimation', 'location' , 'northwest' );
    grid on;

    pause(0.05)
    hold off;

end

%% 3. PLAY AND TUNE THE ALGORITHM

% Here there will be presented different parameters setup for testing

%% 3.1 TEST DIFFERENT TYPES OF MEASUREMENTS (NOT SLALOM)

% Vector of types to test
TYPES = ["TDOA", "AOA", "TDOA + AOA"];

% Initialization of the matrices to store the errors
err_ekf_TYPES = NaN ( length ( TYPES ) , parameters.numberOfSamples );
mse_ekf_TYPES = NaN ( length ( TYPES ) , 1 );

% Model definition
switch data
    case 'tunnel_experiment_slalom.mat'
            
        switch TYPE
            case 'TDOA'
                MODEL = 'NCP';
            case 'AOA'
                MODEL = 'NCV';
            case 'TDOA + AOA'
                MODEL = 'NCV';
        end
    
    otherwise
        MODEL = 'NCV';
end

% Initialization of the matrices to store the estimated paths for all types
switch MODEL
    case 'NCP'
        x_hat_TYPES = NaN ( 2 , parameters.numberOfSamples , length(TYPES) );
        P_hat_TYPES = NaN ( 2 , 2 , parameters.numberOfSamples , length(TYPES) );
    case 'NCV'
        x_hat_TYPES = NaN ( 4 , parameters.numberOfSamples , length(TYPES) );
        P_hat_TYPES = NaN ( 4 , 4 , parameters.numberOfSamples , length(TYPES) );
end


% Run the EFK algorithm for the different types
for i = 1 : length(TYPES)

    % Get the type for this iteration
    TYPE = TYPES(i);

    % Model definition
    switch data
        case 'tunnel_experiment_slalom.mat'
            
            switch TYPE
                case 'TDOA'
                    MODEL = 'NCP';
                case 'AOA'
                    MODEL = 'NCV';
                case 'TDOA + AOA'
                    MODEL = 'NCV';
            end
    
        otherwise
            MODEL = 'NCV';
    end
    
    switch MODEL
        
        case 'NCP'
            
            % Initialization state vector [u_x, u_y]
            UE_init = [ 150 , 0 ];
            UE_init_COV = diag ( [ 10^2 , 10^2 ] );
        
        case 'NCV'
            
            % Initialization state vector [u_x, u_y, v_x, v_y]
    
            switch data
                case 'tunnel_experiment_70kmh.mat'
                    UE_init = [ 0 , 0 , 0 , 0 ];
                case 'tunnel_experiment_100kmh.mat'
                    UE_init = [ 170 , 0 , 0 , 0 ];
            end
            
            UE_init_COV = diag ( [ 10^2 , 10^2 , 300^2 , 300^2 ] );
    
    end
    
    % Initialization of the state vector and covariance
    x = UE_init';
    P = UE_init_COV;
    
    % Compute the estimated path and covariance
    [x_hat, P_hat] = algorithmEKF ( parameters , x , P , TYPE , MODEL , meas_tdoa , global_meas_aoa , AP );
    
    % Store the estimated path and covariance in their matrices
    x_hat_TYPES ( : , : , i ) = x_hat;
    P_hat_TYPES ( : , : , : , i ) = P_hat;
    
    % Compute the errors and MSE
    err_ekf = sqrt ( sum ( ( ground_truth(1:2,:) - x_hat(1:2,:) ).^2, 1 ) );
    mse_ekf = round ( ( 1 / parameters.numberOfSamples ) * ( sum ( err_ekf.^2 ) ) , 2 );
    
    % Store the errors and MSE in their matrices
    err_ekf_TYPES ( i , : ) = err_ekf;
    mse_ekf_TYPES ( i , 1 ) = mse_ekf;
end

% 3.1.1 PLOT THE ERRORS FOR EVERY TYPE

figure(8);

hold on;
for i = 1 : length(TYPES)
    plot (1 : parameters.numberOfSamples, err_ekf_TYPES ( i , : ) , 'MarkerSize' , 10 );
end

legend( ['Error TDOA | MSE = ', num2str(mse_ekf_TYPES(1,1))], ...
        ['Error AOA | MSE =  ', num2str(mse_ekf_TYPES(2,1))], ...
        ['Error TDOA + AOA | MSE = ', num2str(mse_ekf_TYPES(3,1))], ...
        'location' , 'northeast' );

switch data
    case "tunnel_experiment_70kmh.mat"
        fig_title = "Dataset 70 Km/h";
        legend_location = "northeast";
    case "tunnel_experiment_100kmh.mat"
        fig_title = "Dataset 100 Km/h";
        legend_location = "northwest";
    case "tunnel_experiment_slalom.mat"
        fig_title = "Dataset Slalom";
        legend_location = "northwest";
end

title( fig_title , 'FontSize' , 18, 'Margin' , 10 );
xlabel( 'Sample' ); 
ylabel( 'Error [m]' );
grid on
hold off;

% 3.1.2 PLOT THE TRAJECTORIES FOR EVERY TYPE

for time = 1 : parameters.numberOfSamples
    
    figure(9);

    plot( AP(1,:) , AP(2,:) , '^' , 'MarkerSize', 10 , 'MarkerEdgeColor' , [ 0.64 , 0.08 , 0.18 ] , 'MarkerFaceColor' , [ 0.64 , 0.08 , 0.18 ] )
    hold on;
    plot( ground_truth(1,:) , ground_truth(2,:) , 'o','MarkerSize',10,'MarkerEdgeColor',[0.30,0.75,0.93],'MarkerFaceColor',[0.30,0.75,0.93] );
    plot( ground_truth(1,time) , ground_truth(2,time) , 'o','MarkerSize',10,'MarkerEdgeColor',[0.30,0.75,0.93],'MarkerFaceColor',[0.50,0,0] );
    
    for i = 1 : length(TYPES)
        switch i
            case 1
                plot( x_hat_TYPES(1,1:time,i) , x_hat_TYPES(2,1:time,i) , '-r', 'MarkerSize' , 10 );
            case 2
                plot( x_hat_TYPES(1,1:time,i) , x_hat_TYPES(2,1:time,i) , '-b', 'MarkerSize' , 10 );
            case 3
                plot( x_hat_TYPES(1,1:time,i) , x_hat_TYPES(2,1:time,i) , '-k', 'MarkerSize' , 10 );
        end
    end
    
    % Define the axes limits for the figure
    xlim( [-15 185] ) , ylim( [-15 25] )
    
    % Add title, axes labels, and legend
    title ( fig_title , 'FontSize' , 18, 'Margin' , 10 );
    xlabel( 'X [m]' ); 
    ylabel( 'Y [m]' );
    legend( 'AP' , 'True Trajectory' , 'True Current Position', 'EKF TDOA', ...
            'EKF AOA', 'EKF TDOA + AOA', 'location' , legend_location );
    grid on;

    pause(0.05)
    hold off;

end

%% 3.2 TEST DIFFERENT TYPES INITIAL VARIABLES

% Type of measurement definition
TYPE = 'TDOA';

% Model definition
switch data
    case 'tunnel_experiment_slalom.mat'
        
        switch TYPE
            case 'TDOA'
                MODEL = 'NCP';
            case 'AOA'
                MODEL = 'NCV';
            case 'TDOA + AOA'
                MODEL = 'NCV';
        end

    otherwise
        MODEL = 'NCV';
end
         
% Initialization of the matrices to store the estimated paths for all types
% and Initialization of the state vector and covariance sets for testing
switch MODEL
        
    case 'NCP'

        x_test = [ 0 , 0 ;
                   150 , 0 ;
                   160 , 0 ;
                   170 , 0 ];
        P_test = NaN ( 2 , 2 , 6);
        P_test ( : , : , 1 ) = diag ( [ 1000^2 , 1000^2 ] );
        P_test ( : , : , 2 ) = diag ( [ 300^2 , 300^2 ] );
        P_test ( : , : , 3 ) = diag ( [ 100^2 , 100^2 ] );
        P_test ( : , : , 4 ) = diag ( [ 30^2 , 30^2 ] );
        P_test ( : , : , 5 ) = diag ( [ 10^2 , 10^2 ] );
        P_test ( : , : , 6 ) = diag ( [ 3^2 , 3^2 ] );

        x_hat_tests = NaN ( 2 , parameters.numberOfSamples , length ( P_test ) );
        P_hat_tests = NaN ( 2 , 2 , parameters.numberOfSamples , length ( P_test ) );
        
    case 'NCV'

        x_test = [ 0 , 0 , 0 , 0 ;
                   100 , 100 , 0 , 0 ;
                   160 , 0 , 0 , 0 ;
                   170 , 0 , 0 , 0 ];

        P_test = NaN ( 4 , 4 , 6);
        P_test ( : , : , 1 ) = diag ( [ 1000^2 , 1000^2 , 300^2 , 300^2 ] );
        P_test ( : , : , 2 ) = diag ( [ 300^2 , 300^2 , 300^2 , 300^2 ] );
        P_test ( : , : , 3 ) = diag ( [ 100^2 , 100^2 , 300^2 , 300^2 ] );
        P_test ( : , : , 4 ) = diag ( [ 30^2 , 30^2 , 300^2 , 300^2 ] );
        P_test ( : , : , 5 ) = diag ( [ 10^2 , 10^2 , 300^2 , 300^2 ] );
        P_test ( : , : , 6 ) = diag ( [ 3^2 , 3^2 , 300^2 , 300^2 ] );

        x_hat_tests = NaN ( 4 , parameters.numberOfSamples , length ( P_test ) );
        P_hat_tests = NaN ( 4 , 4 , parameters.numberOfSamples , length ( P_test ) );
end

% Initialization of the matrices to store the errors
err_ekf_tests = NaN ( length ( P_test ) , parameters.numberOfSamples );
mse_ekf_tests = NaN ( length ( P_test ) , 1 );

% Run the EFK algorithm for the different types
for i = 1 : length ( P_test )
    
    % Select the initial position from the matrix of initial positions
    x = x_test ( 4 , : )';
    
    % Get the type for this iteration
    P = P_test ( : , : , i );
    
    % Compute the estimated path and covariance
    [x_hat, P_hat] = algorithmEKF ( parameters , x , P , TYPE , MODEL , meas_tdoa , global_meas_aoa , AP );
    
    % Store the estimated path and covariance in their matrices
    x_hat_tests ( : , : , i ) = x_hat;
    P_hat_tests ( : , : , : , i ) = P_hat;
    
    % Compute the errors and MSE
    err_ekf = sqrt ( sum ( ( ground_truth(1:2,:) - x_hat(1:2,:) ).^2, 1 ) );
    mse_ekf = round ( ( 1 / parameters.numberOfSamples ) * ( sum ( err_ekf.^2 ) ) , 2 );
    
    % Store the errors and MSE in their matrices
    err_ekf_tests ( i , : ) = err_ekf;
    mse_ekf_tests ( i , 1 ) = mse_ekf;
end

% 3.2.1 PLOT THE ERRORS FOR EVERY INITIAL COVARIANCE

figure(10);

hold on;
for i = 1 : length ( P_test )
    plot (1 : parameters.numberOfSamples, err_ekf_tests ( i , : ) , 'MarkerSize' , 10 );
end

legend( sprintf('Error %.0f | MSE = %.2e', sqrt(P_test(1,1,1)), mse_ekf_tests(1,1)), ...
        sprintf('Error %.0f | MSE = %.2e', sqrt(P_test(1,1,2)), mse_ekf_tests(2,1)), ...
        sprintf('Error %.0f | MSE = %.2e', sqrt(P_test(1,1,3)), mse_ekf_tests(3,1)), ...
        sprintf('Error %.0f | MSE = %.2e', sqrt(P_test(1,1,4)), mse_ekf_tests(4,1)), ...
        sprintf('Error %.0f | MSE = %.2e', sqrt(P_test(1,1,5)), mse_ekf_tests(5,1)), ...
        sprintf('Error %.0f | MSE = %.2e', sqrt(P_test(1,1,6)), mse_ekf_tests(6,1)), ...
        'location' , 'northeast' );

switch data
    case "tunnel_experiment_70kmh.mat"
        fig_title = 'Dataset 70 Km/h';
        legend_location = "northeast";
    case "tunnel_experiment_100kmh.mat"
        fig_title = 'Dataset 100 Km/h';
        legend_location = "nortwest";
    case "tunnel_experiment_slalom.mat"
        fig_title = 'Dataset Slalom';
        legend_location = "nortwest";
end

title( [fig_title, ' - ', TYPE] , 'FontSize' , 18, 'Margin' , 10 );
xlabel( 'Sample' ); 
ylabel( 'Error [m]' )
%ylim([0 15]);
grid on
hold off;
