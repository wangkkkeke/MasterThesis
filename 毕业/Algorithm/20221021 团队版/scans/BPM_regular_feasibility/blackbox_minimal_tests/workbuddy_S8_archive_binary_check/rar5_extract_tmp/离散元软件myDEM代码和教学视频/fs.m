classdef fs
    %the function class is used in ball class to show the results
    methods(Static)
        %define the frame of box
        function frame=makeFrame(frameSide)
            frame.lef=-frameSide/2;
            frame.rig=frameSide/2;
            frame.fro=-frameSide/2;
            frame.bac=frameSide/2;
            frame.bot=-frameSide/2;
            frame.top=frameSide/2;
        end
        %show a rectangle
        function showRect(x1,y1,z1,x2,y2,z2,style)
            aFX=[x1;x2;x2;x1;x1;x2;x2;x1];
            aFY=[y1;y1;y2;y2;y1;y1;y2;y2];
            aFZ=[z1;z1;z1;z1;z2;z2;z2;z2];
            startMId=[1;2;3;4];
            endMId = [5;6;7;8];
            startBId=[5;6;7;8;1;2;3;4];
            endBId = [6;7;8;5;2;3;4;1];
            fs.showLines(aFX,aFY,aFZ,startMId,endMId,style);
            fs.showLines(aFX,aFY,aFZ,startBId,endBId,style);
            axis equal;
        end
        %X,Y,Z are ball coordinates, the function find ball in XYZ array according to
        %startId and endId, and draw lines between them
        function showLines(X,Y,Z,startId,endId,lineColor)
            LX1=X(startId);LY1=Y(startId);LZ1=Z(startId);%coordinates of start ball-->
            LX2=X(endId);LY2=Y(endId);LZ2=Z(endId);
            LX1=LX1(:)';LY1=LY1(:)';LZ1=LZ1(:)';
            LX2=LX2(:)';LY2=LY2(:)';LZ2=LZ2(:)';
            plot3([LX1;LX2],[LY1;LY2],[LZ1;LZ2],lineColor);%draw lines
        end
        %set general 3D view, USED in build.m
        function general3Dset()
            shading interp;
            colormap('jet');%colormap('default');
            daspect([1 1 1]);
            camlight;
            lighting gouraud;
            view(16,30);
            axis image;
            xlabel('X [m]');ylabel('Y [m]');zlabel('Z [m]');
        end
        %show balls, XYZ coordinates, R radius, V value
        function fig=surfaceValue(X,Y,Z,R,V)
            filter=(R~=0);
            X=X(filter);Y=Y(filter);Z=Z(filter);
            R=R(filter);V=V(filter);
            %limit the number of particles
            maxN=1e7;
            if length(X)>maxN
                border=max(R)*3;
                xFilter=X<min(X)+border|X>max(X)-border;
                yFilter=Y<min(Y)+border|Y>max(Y)-border;
                zFilter=Z<min(Z)+border|Z>max(Z)-border*2;%surface border*2
                filter=xFilter|yFilter|zFilter;
                disp([num2str(sum(filter)) '/' num2str(length(X)) ' surface particles are shown using fs.surfaceValue']);
                X=X(filter);
                Y=Y(filter);
                Z=Z(filter);
                R=R(filter);
                V=V(filter);
            end
            segNum=5;ballNum=length(X);%segNum=13
            rate=1;
            if ~isempty(getappdata(0,'ballRate'))
                rate=getappdata(0,'ballRate');
            end
            if ballNum<500*rate%if ballNum lower than 500, high quality
                segNum=25;
            elseif ballNum<5000*rate%ballNum greater than 5000, low quality
                segNum=19;
            elseif ballNum<50000*rate%ballNum greater than 5000, low quality
                segNum=13;
            elseif ballNum<500000*rate%ballNum greater than 5000, low quality
                segNum=7;
            elseif ballNum<1000000*rate%ballNum greater than 5000, low quality
                segNum=5;
            end
            [ballX,ballY,ballZ]=sphere(segNum-1);
            ballX=ballX';ballY=ballY';ballZ=ballZ';
            %<---------------------get mesh--------------------->
            row=ones(1,segNum*segNum);
            RowX=X*row;%X values are in rows
            BlockX=reshape(RowX',segNum,segNum*ballNum);%X values are in block, blocks are along horizontal direction
            RowY=Y*row;
            BlockY=reshape(RowY',segNum,segNum*ballNum);
            RowZ=Z*row;
            BlockZ=reshape(RowZ',segNum,segNum*ballNum);
            RowR=R*row;
            BlockR=reshape(RowR',segNum,segNum*ballNum);
            RowV=V*row;
            BlockV=reshape(RowV',segNum,segNum*ballNum);
            
            rowBall=ones(1,ballNum);
            RowBallX=ballX(:)*rowBall;
            BlockBallX=reshape(RowBallX,segNum,segNum*ballNum);
            RowBallY=ballY(:)*rowBall;
            BlockBallY=reshape(RowBallY,segNum,segNum*ballNum);
            RowBallZ=ballZ(:)*rowBall;
            BlockBallZ=reshape(RowBallZ,segNum,segNum*ballNum);
            
            meshX=BlockX+BlockBallX.*BlockR;%block data of sphere is along horizontal direction
            meshY=BlockY+BlockBallY.*BlockR;
            meshZ=BlockZ+BlockBallZ.*BlockR;
            meshV=BlockV;
            %<---------------------end get mesh--------------------->
            fig=surf(meshX,meshY,meshZ,meshV);%surf support GPU
        end
    end
end

