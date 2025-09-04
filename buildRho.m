function [rho] = buildRho ( tdoa_vector ,  aoa_vector , TYPE )
    
    % Get the number of indexes of non-NaN TDOA and AOA measurements
    tdoa_nonNaNIndices = ~ isnan ( tdoa_vector );
    aoa_nonNaNIndices = ~ isnan ( aoa_vector );
    
    % Obtain the TDOA and AOA measurements
    rho_tdoa = tdoa_vector ( tdoa_nonNaNIndices );
    rho_aoa = aoa_vector ( aoa_nonNaNIndices );
    
    % Build the measurements vector rho
    switch TYPE
        case 'TDOA'
            rho = rho_tdoa;
        case 'AOA'
            rho = rho_aoa;
        case 'TDOA + AOA'
            rho = vertcat ( rho_tdoa , rho_aoa );
    end

end