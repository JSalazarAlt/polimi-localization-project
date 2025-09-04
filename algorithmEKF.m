function [x_hat, P_hat] = algorithmEKF ( parameters , x , P , TYPE , MODEL , meas_tdoa , meas_aoa , AP )
    
    switch MODEL
    
        case 'NCP'
            
            % Initialization state vector [u_x, u_y]
            x_hat = NaN ( 2 , parameters.numberOfSamples );
            P_hat = NaN ( 2 , 2 , parameters.numberOfSamples );
        
        case 'NCV'
            
            % Initialization state vector [u_x, u_y, v_x, v_y]
            x_hat = NaN ( 4 , parameters.numberOfSamples );
            P_hat = NaN ( 4 , 4 , parameters.numberOfSamples );
    end

    % -------------------------------------------------------------------------
    
    % 2.2 EXTENDED KALMAN FILTER
        
    % Loop through the samples
    for time = 1 : parameters.numberOfSamples 
        
        % Get the measurements of TDOA and AOA for the corresponding time
        tdoa_vector = meas_tdoa ( 1 : 9 , time );
        aoa_vector = meas_aoa ( 1 : 10 , time );
    
        reference_AP = parameters.reference ( time );
        
        switch MODEL
            
            case 'NCP'
                
                % Build matrices F and Q
                F = eye(2);
                Q = diag ( [10 10] );
    
            case 'NCV'
    
                % Get the sampling time T from the sampling time vector
                if time > 1
                    T = parameters.samplingTime ( time - 1 );
                else
                    T = 0;
                end
                
                % Build the matrix F for the current sampling time T
                F = [ 1 , 0 , T , 0 ;
                      0 , 1 , 0 , T ;
                      0 , 0 , 1 , 0 ;
                      0 , 0 , 0 , 1 ];
                
                % Build matrices L and Q for the sampling time T
                L = [ 0.5*T^2 * eye(2) ; T * eye(2) ]; 
                Q = parameters.sigmaDriving * ( L * L' );
                
        end
        
        % Prediction equations
        x = F * x;  % Predict next state
        P = F * P * F' + Q;  % Predict next covariance
    
        % Build the covariance matrix R
        R = buildCovarianceMatrixR ( parameters , tdoa_vector , aoa_vector , TYPE );
                
        % Build the measurements vector rho
        rho = buildRho ( tdoa_vector , aoa_vector , TYPE );
                
        % Build the measurements model vector h(u)
        h = measurementModel ( reference_AP , tdoa_vector , aoa_vector , x(1:2) , AP(1:2,:) , TYPE );
        
        % Build the innovation term
        innovation_term = buildInnovationTerm ( tdoa_vector , rho , h , TYPE );
        
        % Build the Jacobian matrix H according to the model
        switch MODEL
            case 'NCP'
                H = buildJacobianMatrixH ( reference_AP , tdoa_vector , aoa_vector , x(1:2) , AP(1:2,:) , TYPE );      
            case 'NCV'
                H = buildJacobianMatrixH ( reference_AP , tdoa_vector , aoa_vector , x(1:2) , AP(1:2,:) , TYPE );
                H_add = zeros ( size ( H , 1 ) , 2 );
                H = [ H , H_add ];
        end
        
        tdoa_nonNaNIndices = find ( ~ isnan( tdoa_vector ) );
        aoa_nonNaNIndices = find ( ~ isnan ( aoa_vector ) );
    
        switch TYPE
            case 'TDOA'
                valid = length ( tdoa_nonNaNIndices );
            case 'AOA'
                valid = length ( aoa_nonNaNIndices );
            case 'TDOA + AOA'
                valid = length ( tdoa_nonNaNIndices ) + length ( aoa_nonNaNIndices );
        end
            
        if valid > 0
    
            % Update equations
            G = P * H' / ( H * P * H' + R );
            x = x + G * innovation_term;
            P = P - G * H * P;
    
        end
            
        % Store the estimated state
        x_hat ( : , time ) = x;
        P_hat ( : , : , time ) = P;
       
    end
