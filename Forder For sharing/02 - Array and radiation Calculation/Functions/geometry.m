function [mesh_points,dx] = geometry(params,typpe)

switch typpe
    %% Sphere
        case 'sphere'
            r = params.radius;
            c = params.center;
            dx = params.dx;
            %% Check number of mesh points
                Nmax = params.Nmax;
                Vol = 4*pi/3*r^3;
                N_lattice = Vol/dx^3;
                if N_lattice>Nmax
                    dx = round((Vol/Nmax)^(1/3)*1e10)/1e10;
                    disp('mesh size increased');
                end
            %% Draw structure    
                x = 0:dx:r+dx; x = [-fliplr(x(2:end)) x];
                cont_mesh = 1;
                for i=1:length(x)
                    for j=1:length(x)
                        for k=1:length(x)
                            if (sqrt(x(i)^2 + x(j)^2 + x(k)^2)<r)
                                mesh_points(:,cont_mesh) = [x(i);x(j);x(k)] + c;
                                cont_mesh = cont_mesh+1;
                            end
                        end
                    end
                end
    %% Box            
        case 'Box'
                lx = params.lx;
                ly = params.ly;
                lz = params.lz;
                c = params.center;
                dx = params.dx;
                %% Check number of mesh points
                    Nmax = params.Nmax;
                    Vol = lx*ly*lz;
                    N_lattice = Vol/dx^3;
                    if N_lattice>Nmax
                        dx = round((Vol/Nmax)^(1/3)*1e10)/1e10;
                        dx = lz/floor(lz/dx);
                        disp('mesh size increased');
                    end
                %% Draw structure    
                    x = -lx/2+dx/2:dx:lx/2*1.1-dx/2; %x = [-fliplr(x(2:end)) x];
                    y = -ly/2+dx/2:dx:ly/2*1.1-dx/2; %y = [-fliplr(y(2:end)) y];
                    z = -lz/2+dx/2:dx:lz/2*1.1-dx/2; %z = [-fliplr(z(2:end)) z];
                    cont_mesh = 1;
                    for i=1:length(x)
                        for j=1:length(y)
                            for k=1:length(z)
                                if (abs(x(i))<=lx)&&(abs(y(j))<=ly)&&(abs(z(k))<=lz)
                                    mesh_points(:,cont_mesh) = [x(i);y(j);z(k)] + c;
                                    cont_mesh = cont_mesh+1;
                                end
                            end
                        end
                    end
 %% Box            
    case 'Cylinder'
                radius = params.radius;
                h = params.h;
                c = params.center;
                dx = params.dx;
                %% Check number of mesh points
                    Nmax = params.Nmax;
                    Vol = pi*(radius)^2*h;
                    N_lattice = Vol/dx^3;
                    if N_lattice>Nmax
                        dx = round((Vol/Nmax)^(1/3)*1e10)/1e10;
                        disp('mesh size increased');
                    end
                %% Draw structure    
                    x = 0:dx:radius+dx/2; x = [-fliplr(x(2:end)) x];
                    y = x;
                    z = 0:dx:h/2-dx/2; z = [-fliplr(z(2:end)) z];
                    cont_mesh = 1;
                    for i=1:length(x)
                        for j=1:length(y)
                            for k=1:length(z)
                                if ((sqrt(x(i)^2 + y(j)^2)) <= radius)&&(abs(z(k))<=h/2-dx/4)
                                    mesh_points(:,cont_mesh) = [x(i);y(j);z(k)] + c;
                                    cont_mesh = cont_mesh+1;
                                end
                            end
                        end
                    end

 %% Ring            
    case 'Ring'
                radius_outer = params.radius_outer;
                radius_inner = params.radius_inner;
                h = params.h;
                c = params.center;
                dx = params.dx;
                %% Check number of mesh points
                    Nmax = params.Nmax;
                    Vol = pi*(radius_outer^2-radius_inner^2)*h;
                    N_lattice = Vol/dx^3;
                    if N_lattice>Nmax
                        dx = round((Vol/Nmax)^(1/3)*1e10)/1e10;
                        dx = h/floor(h/dx);
                        disp('mesh size increased');
                    end
                %% Draw structure    
                    x = 0:dx:radius_outer+dx/2; x = [-fliplr(x(2:end)) x];
                    y = x;
                    if mod(h/dx,2) == 1
                        z = 0:dx:h/2-dx/2; z = [-fliplr(z(2:end)) z];
                    else
                        z = dx/2:dx:h/2-dx/2; z = [-fliplr(z(1:end)) z];
                    end
                    cont_mesh = 1;
                    for i=1:length(x)
                        for j=1:length(y)
                            for k=1:length(z)
                                if (sqrt(x(i)^2 + y(j)^2)) <= radius_outer && sqrt(x(i)^2 + y(j)^2) >= radius_inner && (abs(z(k))<=h/2-dx/4)
                                    mesh_points(:,cont_mesh) = [x(i);y(j);z(k)] + c;
                                    cont_mesh = cont_mesh+1;
                                end
                            end
                        end
                    end



    otherwise
        disp('geometry not available')
end
end
