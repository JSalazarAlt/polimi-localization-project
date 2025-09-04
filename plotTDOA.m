function plotTDOA ( parameters , time , meas_tdoa )
    
    % Define the limits of the figure
    xlim([0 time(end)])

    % Plot all TDOAs
    hold on;
    for a = 1 : ( parameters.numberOfAP - 1 )
        plot ( time , meas_tdoa(a,:) , '.' );
    end

    % Format axes and grid
    grid on;
    xlabel ( 'Time [s]' ); 
    ylabel ( 'TDOA [m]' );
    
end