function [ h ] = measurementModel ( reference , tdoa_vector ,  aoa_vector , UE , AP , TYPE )
    
    % Get the indexes of non-NaN TDOA and AOA measurements
    tdoa_nonNaNIndices = find ( ~ isnan( tdoa_vector ) );
    aoa_nonNaNIndices = find ( ~ isnan ( aoa_vector ) );

    % Compute the distances between UE and APs
    distanceUEAP = sqrt ( sum ( ( UE - AP ).^2 , 1 ) );
    
    switch TYPE
        
        case 'TDOA'

            % Initialize model vector u for non-NaN TDOA measurements
            h_length = length ( tdoa_nonNaNIndices );
            h = zeros ( h_length , 1 );
            
            % Build the model vector h(u)
            for a = 1 : h_length
                
                % Get the non-NaN index for the iteration
                index = tdoa_nonNaNIndices(a);
                
                % Compute the difference of distances w.r.t. AP reference
                if index < reference
                    h(a) = distanceUEAP ( index ) - distanceUEAP ( reference );
                else
                    h(a) = distanceUEAP ( index + 1 ) - distanceUEAP ( reference );
                end
                
            end
        
        case 'AOA'
            
            % Initialize model vector h(u) for non-NaN AOA measurements
            h_length = length ( aoa_nonNaNIndices ) ;
            h = zeros ( h_length , 1 );
            
            % Build the model vector h(u)
            for a = 1 : h_length

                % Get the non-NaN index for the iteration
                index = aoa_nonNaNIndices(a);

                % Get the AP position for the non-NaN index
                APi = AP ( : , index );
                
                % Compute arctan of the UE position w.r.t. AP position
                h(a) = atan2 ( ( UE(2) - APi(2) ) , ( UE(1) - APi(1) ) );

            end

        case 'TDOA + AOA'

            % Initialize model vector h(u) for non-NaN TDOA + AOA measurements
            h_length = length ( tdoa_nonNaNIndices ) + length ( aoa_nonNaNIndices );
            h = zeros ( h_length , 1 );
            
            % Build the model vector h(u)
            for a = 1 : h_length
                
                % Build the part corresponding to TDOA measurements
                if a <= length ( tdoa_nonNaNIndices )
                    index = tdoa_nonNaNIndices(a);
                    if index < reference
                        h(a) = distanceUEAP ( index ) - distanceUEAP ( reference );
                    else
                        h(a) = distanceUEAP ( index + 1 ) - distanceUEAP ( reference );
                    end
                
                % Build the part corresponding to AOA measurements
                else
                    index = aoa_nonNaNIndices( a - length ( tdoa_nonNaNIndices ) );
                    APi = AP ( : , index );
                    h(a) = atan2 ( ( UE(2) - APi(2) ) , ( UE(1) - APi(1) ) );
                    
                end
                
            end
    
    end

end