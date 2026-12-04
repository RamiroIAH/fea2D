function plot_mesh(NDS,ELS)
    
    x = NDS(:,1);
    y = NDS(:,2);
    
    figure;
    triplot(ELS,x,y, "r-")
    hold on;
    plot(x,y,'k.',"MarkerSize",8)
    hold off;
    title('TriMesh');

end