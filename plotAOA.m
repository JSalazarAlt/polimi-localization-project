function plotAOA ( parameters , time , meas_aoa )
    
    % Define the limits of the figure
    xlim([0 time(end)])

    % Plot azimuth of AOAs
    subplot ( 2 , 1 , 1 );
    hold on;
    for a = 1 : parameters.numberOfAP
        plot ( time , meas_aoa ( a , : ) , '.' );
    end

    % Format axes and grid
    grid on;
    xlabel ( 'Time [s]' ); 
    ylabel ( 'AOA az [deg]' );

    % Plot elevation of AOAs
    subplot ( 2 , 1 , 2  );
    hold on;
    for a = 11 : ( 10 + parameters.numberOfAP )
        plot( time , meas_aoa( a , : ) , '.' );
    end

    % Format axes and grid
    grid on;
    xlabel ( 'Time [s]' ); 
    ylabel ( 'AOA el [deg]' );

end