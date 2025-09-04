function [R] = buildCovarianceMatrixR ( parameters , tdoa_vector ,  aoa_vector , TYPE )
    
    % Get the number of indexes of non-NaN TDOA and AOA measurements
    tdoa_nonNaNIndices = ~ isnan ( tdoa_vector );
    aoa_nonNaNIndices = ~ isnan ( aoa_vector );
    
    % Define the variances for the diagonal components
    variances_tdoa = repmat( parameters.sigmaTDOA.^2 , 1 , sum ( tdoa_nonNaNIndices == 1 ) );
    variances_aoa = repmat( parameters.sigmaAOA.^2 , 1 , sum ( aoa_nonNaNIndices == 1 ) );
    
    % Build the covariance matrix R
    switch TYPE
        case 'TDOA'
            R = diag ( horzcat( variances_tdoa ) );
        case 'AOA'
            R = diag ( horzcat( variances_aoa ) );
        case 'TDOA + AOA'
            R = diag ( horzcat( variances_tdoa , variances_aoa ) );
    end

end