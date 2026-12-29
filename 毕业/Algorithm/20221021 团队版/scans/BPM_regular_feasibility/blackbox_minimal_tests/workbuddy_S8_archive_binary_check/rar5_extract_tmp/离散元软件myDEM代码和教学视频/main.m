X=[0;0];%define the coordinates and radius
Y=[0;0];
Z=[9;10];
R=[2;1];
VX=[0;6];%define the velocity
VY=[6;0];
VZ=[-20;-20];
frameSide=40;%define the box size
loopNum=100;
pauseTime=0.1;

B=ball(X,Y,Z,R);%build ball model
B.frame=fs.makeFrame(frameSide);%set the box frame
B.VX=VX;%set the velocity
B.VY=VY;
B.VZ=VZ;
B.dt=0.1;%set the step time

for i=1:loopNum
    B.move();%move one step time
    B.limitInFrame();%limit balls in the frame
    clf;%clear the figure
    B.showBall();%show the result
    pause(pauseTime);
end

%homework: Improve the myDEM app
%based on the principle of the discrete element method, improve the code to
%simulate the interation between two particles.
%tip: new properties, such as mass, stiffness should be added to the ball
%class; use lower stiffness, and calculate the step time (dt).

%please send the homework to chunliu@nju.edu.cn in 2 weeks, the submited
%file should include all the source files, and a document that introduces
%your program. Please put all the files in a yourname.zip file.
