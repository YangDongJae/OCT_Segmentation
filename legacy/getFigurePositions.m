function pos = getFigurePositions(screenID, dim)

set(0,'Units','pixels')
monitorpos = get(0,'MonitorPositions');

sw = monitorpos(screenID,3)-monitorpos(screenID,1);
sh = monitorpos(screenID,4)-monitorpos(screenID,2);
ox = monitorpos(screenID,1);
oy = monitorpos(1,4)-monitorpos(screenID,4);

if screenID == 1
    th = 40;
elseif screenID == 2
    th = 0;
end

pos = cell(dim);

for ii = 1:dim(1)
    for jj = 1:dim(2)
        pos{ii,jj} = [ox+(jj-1)*sw/dim(2)+1, oy+th+(dim(1)-ii)*(sh-th)/dim(1)+1, sw/dim(2),(sh-th)/dim(1)+1];
    end
end