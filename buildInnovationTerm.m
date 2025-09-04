function [innovationTerm] = buildInnovationTerm ( tdoa_vector , rho , h , TYPE )
    
    % Get the indexes of non-NaN TDOA and AOA measurements
    tdoa_nonNaNIndices = find ( ~ isnan( tdoa_vector ) );

    % Get the indexes of non-NaN TDOA and AOA measurements
    num_tdoa = length ( tdoa_nonNaNIndices );

    switch TYPE
        
        case 'TDOA'
            innovationTerm = ( rho - h );
        case 'AOA'
            %innovationTerm = mod ( ( rho - h ) + pi , 2*pi ) - pi;
            innovationTerm = wrapToPi( rho - h );
        case 'TDOA + AOA'
            if num_tdoa > 0
                innovationTerm_tdoa = ( rho ( 1 : num_tdoa ) - h ( 1 : num_tdoa ) );
                innovationTerm_aoa = wrapToPi ( rho ( num_tdoa + 1 : end ) - h ( num_tdoa + 1 : end ) );
                innovationTerm = vertcat ( innovationTerm_tdoa , innovationTerm_aoa );
            else
                innovationTerm = mod ( ( rho - h ) + pi , 2*pi ) - pi;
            end
    
    end

end