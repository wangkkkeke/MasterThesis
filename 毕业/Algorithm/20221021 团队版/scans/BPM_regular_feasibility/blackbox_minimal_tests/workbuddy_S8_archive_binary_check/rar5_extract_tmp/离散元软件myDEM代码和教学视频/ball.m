classdef ball<handle
    %this code is used to simulate the motion of two balls
    %Discrete element method can be further added
        
    properties
        X;%coordinates of balls
        Y;
        Z;
        R;%radius
        VX;%velocity
        VY;
        VZ;
        dt=0;%step time
        g=-9.8;
        frame;
    end
    
    methods
        %construct a ball object
        function obj = ball(X,Y,Z,R)
            obj.X=X;
            obj.Y=Y;
            obj.Z=Z;
            obj.R=R;
            obj.VX=zeros(size(X));
            obj.VY=zeros(size(X));
            obj.VZ=zeros(size(X));
        end
        %move the ball in one step time
        function move(obj)
            obj.VZ=obj.VZ+obj.g*obj.dt;
            obj.X=obj.X+obj.VX*obj.dt;
            obj.Y=obj.Y+obj.VY*obj.dt;
            obj.Z=obj.Z+obj.VZ*obj.dt;
        end
        %limit all the balls in the frame
        function limitInFrame(obj)
            F=obj.frame;

            filter=obj.X-obj.R<F.lef;
            obj.VX(filter)=-obj.VX(filter);
            obj.X(filter)=F.lef*2+obj.R(filter)*2-obj.X(filter);

            filter=obj.X+obj.R>F.rig;
            obj.VX(filter)=-obj.VX(filter);
            obj.X(filter)=F.rig*2-obj.R(filter)*2-obj.X(filter);
            
            filter=obj.Y-obj.R<F.fro;
            obj.VY(filter)=-obj.VY(filter);
            obj.Y(filter)=F.fro*2+obj.R(filter)*2-obj.Y(filter);

            filter=obj.Y+obj.R>F.bac;
            obj.VY(filter)=-obj.VY(filter);
            obj.Y(filter)=F.bac*2-obj.R(filter)*2-obj.Y(filter);
            
            filter=obj.Z-obj.R<F.bot;
            obj.VZ(filter)=-obj.VZ(filter);
            obj.Z(filter)=F.bot*2+obj.R(filter)*2-obj.Z(filter);

            filter=obj.Z+obj.R>F.top;
            obj.VZ(filter)=-obj.VZ(filter);
            obj.Z(filter)=F.top*2-obj.R(filter)*2-obj.Z(filter);
        end
        %show the balls and the frame
        function showBall(obj)
            fs.surfaceValue(obj.X,obj.Y,obj.Z,obj.R,obj.R);
            fs.general3Dset();
            hold all;
            obj.showFrame();
        end
        function showFrame(obj)
            F=obj.frame;
            fs.showRect(F.lef,F.fro,F.bot,F.rig,F.bac,F.top,'-b');
        end
    end
end

