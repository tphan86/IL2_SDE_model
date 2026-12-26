function styleFigure(fig)
%STYLEFIGURE Readable publication exports regardless of MATLAB's user theme.
if isprop(fig,'Theme') 
    fig.Theme='light'; 
end
fig.Color='w';
axesHandles=findall(fig,'Type','axes');
for ax=axesHandles.'
    ax.Color='w'; 
    ax.XColor=[0.15 0.15 0.15]; 
    ax.ZColor=[0.15 0.15 0.15];
    if isscalar(ax.YAxis) 
        ax.YColor=[0.15 0.15 0.15]; 
    end
    ax.GridColor=[0.65 0.65 0.65]; 
    ax.MinorGridColor=[0.75 0.75 0.75];
    ax.Title.Color='k'; 
    ax.XLabel.Color='k'; 
    ax.YLabel.Color='k';
end
legends=findall(fig,'Type','legend');
for lg=legends.'
    lg.Color='w'; 
    lg.TextColor='k'; 
    lg.EdgeColor=[0.65 0.65 0.65];
end
bars=findall(fig,'Type','colorbar');
for cb=bars.' 
    cb.Color='k'; 
end
titles=findall(fig,'Tag','suptitle');
for st=titles.' 
    st.Color='k'; 
end
end
