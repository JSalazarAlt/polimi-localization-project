function plotTrajectories( parameters , AP , ground_truth_path , estimated_path , TYPE )

    xmin = parameters.xmin;
    ymin = parameters.ymin;
    xmax = parameters.xmax;
    ymax = parameters.ymax;
    
    xlim( [xmin-15 xmax+15] );
    ylim( [ymin-15 ymax+15] );
    
    hold on;

    plot( AP(1,:) , AP(2,:) , '^' , 'MarkerSize', 10 , 'MarkerEdgeColor' , [ 0.64 , 0.08 , 0.18 ] , 'MarkerFaceColor' , [ 0.64 , 0.08 , 0.18 ] )
    plot( ground_truth_path(1,:) , ground_truth_path(2,:) , 'o','MarkerSize',10,'MarkerEdgeColor',[0.30,0.75,0.93],'MarkerFaceColor',[0.30,0.75,0.93] );
    plot( estimated_path(1,:) , estimated_path(2,:) , 'r-' , 'MarkerSize' , 10 );

    legend( 'AP' , 'Ground Truth' , 'Estimated', 'location' , 'best' );
    title ( ['True vs EFK Trajectory - ', TYPE] , 'FontSize' , 18  , 'Margin' , 10 );
    xlabel( 'X [m]' ); 
    ylabel( 'Y [m]' );
    grid on;

end