function [res,Max] = targ_d(x,a)
% targ_d - 2D target density (separable peaky function) used in the
% dimension-scaling experiments of erraqabi2016pliable. The active
% definition is "Version 3" below; "Version 1" and "Version 2" are
% earlier alternatives kept for reproducibility of intermediate runs.
%%%%%% Version 1 %%%%%%
% if nargin < 2
%     a = 1;
%     R = 1;
%     M = 1/quad2d(@(r,t) r.*exp(a*cos(4*pi*r.^2)),0,R,0,2*pi);
% end
% b=2;
% if nargin < 3
%     a = 1;
%     M = 1/quad2d(@(r,t) r.*exp(a*cos(b*pi*r.^2+0.5*pi)),0,1,0,2*pi);
% end
% if nargin < 4
%     M = 1/quad2d(@(r,t) r.*exp(a*cos(b*pi*r.^2+0.5*pi)),0,1,0,2*pi);
% end
% res = M*exp(a*cos(b*pi*x(1,:).^2+b*pi*x(2,:).^2+0.5*pi));
% %m = a*((R^2 >= 0.5*pi) + (R^2 < 0.5*pi)*sin(R^2));
% Max = M*exp(a);

%%%%%% Version 2 %%%%%%
% if nargin < 2
%     a = 4;
%     M = 1/quad2d(@(z,t) (sin(a*pi*z-pi/2)+1).*(sin(a*pi*t-pi/2)+1),0,1,0,1);
% end
% if nargin < 3
%     M = 1/quad2d(@(z,t) (sin(a*pi*z-pi/2)+1).*(sin(a*pi*t-pi/2)+1),0,1,0,1);
% end
% 
% res = M*(sin(a*pi*x(1,:)-pi/2)+1).*(sin(a*pi*x(2,:)-pi/2)+1);

%Max = 4*M;
Max = 2;
res = (sin(a*pi*x(:,1)-pi/2)+1).*(sin(a*pi*x(:,2)-pi/2)+1);

end