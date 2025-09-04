function [ H ] = buildJacobianMatrixH ( reference , tdoa_vector , aoa_vector , UE , AP , TYPE )
    
    % Get the indexes of non-NaN TDOA and AOA measurements
    tdoa_nonNaNIndices = find ( ~ isnan( tdoa_vector ) );
    aoa_nonNaNIndices = find ( ~ isnan ( aoa_vector ) );

    % Compute the distances between UE and APs
    distanceUEAP = sqrt ( sum ( ( UE - AP ).^2 , 1 ) ); 
    
    switch TYPE
        
        case 'TDOA'

            % Initialize Jacobian matrix for non-NaN TDOA measurements
            H_length = length( tdoa_nonNaNIndices );
            H = zeros( H_length , 2 );
            
            % Build the Jacobian matrix H
            for a = 1 : H_length
                
                % Get the reference AP and its position
                APj = AP ( : , reference );
                
                % Obtain the direction cosines w.r.t the reference AP
                directionCosineXj = ( UE(1)- APj(1) ) / distanceUEAP(reference);
                directionCosineYj = ( UE(2)- APj(2) ) / distanceUEAP(reference);
                
                % Get the non-NaN index for the iteration
                index = tdoa_nonNaNIndices(a);
                        
                if index < reference
                    % Get the index of the AP for the measurement
                    APi = AP ( : , index );

                    % Obtain the direction cosines w.r.t the corresponding AP
                    directionCosineXi = ( UE(1)- APi(1) ) / distanceUEAP( index );
                    directionCosineYi = ( UE(2)- APi(2) ) / distanceUEAP( index );
                else
                    % Get the index of the AP for the measurement
                    APi = AP ( : , index + 1 );

                    % Obtain the direction cosines w.r.t the corresponding AP
                    directionCosineXi = ( UE(1)- APi(1) ) / distanceUEAP( index + 1 );
                    directionCosineYi = ( UE(2)- APi(2) ) / distanceUEAP( index + 1 );
                end
                
                % Define components of Jacobian matrix        
                Hx_TDOA = directionCosineXi - directionCosineXj;
                Hy_TDOA = directionCosineYi - directionCosineYj;
                
                % Insert components into Jacobian matrix
                H ( a , : ) = [ Hx_TDOA , Hy_TDOA ];

            end

        case 'AOA'
            
            % Initialize Jacobian matrix for non-NaN AOA measurements
            H_length = length( aoa_nonNaNIndices );
            H = zeros ( H_length , 2 );

            % Build the Jacobian matrix H
            for a = 1 : H_length
                
                % Get the non-NaN index for the iteration
                index = aoa_nonNaNIndices(a);
                
                % Obtain the direction cosines w.r.t the corresponding AP
                APi = AP ( : , index );
                directionCosineXi = ( UE(1) - APi(1) ) / distanceUEAP( index );
                directionCosineYi = ( UE(2) - APi(2) ) / distanceUEAP( index );
                
                % Define components of Jacobian matrix
                Hx_AOA = - directionCosineYi / distanceUEAP( index );
                Hy_AOA = directionCosineXi / distanceUEAP( index );
                
                % Insert components into Jacobian matrix
                H ( a , : ) = [ Hx_AOA , Hy_AOA ];
            
            end

        case 'TDOA + AOA'

            % Initialize Jacobian matrix for non-NaN TDOA + AOA measurements
            H_length = length ( tdoa_nonNaNIndices ) + length ( aoa_nonNaNIndices );
            H = zeros ( H_length , 2 );

            % Build the Jacobian matrix H
            for a = 1 : H_length
                
                if a <= length( tdoa_nonNaNIndices )
                
                    % Get the reference AP and its position
                    APj = AP ( : , reference );
                    
                    % Obtain the direction cosines w.r.t the reference AP
                    directionCosineXj = ( UE(1)- APj(1) ) / distanceUEAP( reference );
                    directionCosineYj = ( UE(2)- APj(2) ) / distanceUEAP( reference );
                    
                    % Get the non-NaN index for the iteration
                    index = tdoa_nonNaNIndices(a);
                            
                    if index < reference
                        % Get the index of the AP for the measurement
                        APi = AP ( : , index );
    
                        % Obtain the direction cosines w.r.t the corresponding AP
                        directionCosineXi = ( UE(1)- APi(1) ) / distanceUEAP( index );
                        directionCosineYi = ( UE(2)- APi(2) ) / distanceUEAP( index );
                    else
                        % Get the index of the AP for the measurement
                        APi = AP ( : , index + 1 );
    
                        % Obtain the direction cosines w.r.t the corresponding AP
                        directionCosineXi = ( UE(1)- APi(1) ) / distanceUEAP( index + 1 );
                        directionCosineYi = ( UE(2)- APi(2) ) / distanceUEAP( index + 1 );
                    end
                    
                    % Define components of Jacobian matrix        
                    Hx_TDOA = directionCosineXi - directionCosineXj;
                    Hy_TDOA = directionCosineYi - directionCosineYj;
                    
                    % Insert components into Jacobian matrix
                    H ( a , : ) = [ Hx_TDOA , Hy_TDOA ];
               
                else
      
                    % Get the non-NaN index for the iteration
                    index = aoa_nonNaNIndices ( a - length( tdoa_nonNaNIndices ) );
                    
                    % Obtain the direction cosines w.r.t the corresponding AP
                    APi = AP ( : , index );
                    directionCosineXi = ( UE(1) - APi(1) ) / distanceUEAP( index );
                    directionCosineYi = ( UE(2) - APi(2) ) / distanceUEAP( index );
                    
                    % Define components of Jacobian matrix
                    Hx_AOA = - directionCosineYi / distanceUEAP(index);
                    Hy_AOA = directionCosineXi / distanceUEAP(index);
                    
                    % Insert components into Jacobian matrix
                    H ( a , : ) = [ Hx_AOA , Hy_AOA ];

                end

            end

    end
    
end