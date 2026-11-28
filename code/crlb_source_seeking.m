clear;
clc();
%%

% Define 10 different source positions
sources = [
    %[-87, -45];    % Quadrant I
    %[-43, 88];   % Quadrant II
    %[93, -120];  % Quadrant III
    %[-84, 120];   % Quadrant IV
    %[105, -50];    % Quadrant I
    [167, 55];   % Quadrant II
    [197, 75];  % Quadrant III
    [-32, 65];   % Quadrant IV
    %[42, 73];    % Quadrant I
    %[60, 50];   % Quadrant II
    %[-60,66];];
    ]

% Define 10 different 2-digit random seeds
random_seeds = [54,97,23,75];

% Loop over each source and random seed
for z = 1:8

    % Set the current source and random seed
    source = sources(z, :);
    random_seed = random_seeds(z);
    %random_seed = 18;
    %source = [-50,-50];
    rng(random_seed);

    initial_guess = [100,100];
   % random_seed = 18;
   % source = [-50,-50];
    %rng(random_seed);
    %rho = [50,50]; % how do you define it for the first time in stochastic problem ? (assumed unknown)
    mu = 1; % source parameter, emission rate in kg /sec
    k = 25; % source parameter, diffusivity constant in m^2/s
    t0 = -100.0; % initial time, (assumed unknown)
    b = 10^-4; %sensor bias in kg/m^3, response to foreign substace, 
    %sigma_e = 10^-6; % standard deviation for random error in kg/m^3
    sigma_e = 1e-6;  % Standard deviation of the error
    m = 1;
    
    % Constants
    v = 5;                  % linear speed in m/s
    r = 250;                % radius of the circle in meters
    pause_interval = 10;    % time interval for pauses in seconds
    total_time = 400;       % total time of simulation in seconds
    x0 = 250;               % initial x-coordinate
    y0 = 0;                 % initial y-coordinate
    
    %rng(0);
    
    % Calculate initial angle and angular speed
    theta0 = atan2(y0, x0);
    omega = v / r;          % angular speed in rad/s
    
    % Initialize measurements matrix
    measurements = [];
    err = sigma_e *randn();
    % Loop over each time interval
    for t = 0:pause_interval:total_time
    
        % Calculate the angle at the current time
        theta_circle = omega * t + theta0;
        
        % Calculate the current position
        x = floor(r * cos(theta_circle));
        y = floor(r * sin(theta_circle));
        % disp(x);
        % disp(y);
        
        % Call sensor model
        rt = [x, y];
        y_temp = getConcentration(x,y,t,source);
        err = sigma_e * randn();
        %A_temp = (y_temp - err - b)/mu; %without 1
        scaleFactor = 1e4;  % Adjust this as needed
        y_temp = y_temp* scaleFactor;
        y_temp = double(y_temp);
        %y_temp = round(y_temp,15);
        %A_temp = round(A_temp,8);
        % x = double(x);
         %y = double(y);
         %t = double(t);
        
        % Store all data
        measurements = [measurements; x,y,t,y_temp  ];
    end
    disp("Measurements");
    disp(size(measurements));
    disp(measurements);
    
    
    
    theta_hat = initial_guess;
    % %estimate theta_hat with initial guess, later implement such that it is
    % %inside the circle itself, can use other techniques to choose (-50,-50)
    % %lateron
    %initial_guess = measurements(end,1:2) - [10,10];
    
    %Compute A(p,2) and D_theta(p,4)  with estimated theta_hat for individual
    %timesteps and append in main matrix
    del_T = 10;
    time = measurements(:,3);
    locations = measurements(:,1:2);
    
    A=[];
    D_theta = [];
    [rowCount, colCount] = size(locations);
    
    %update theta_hat with new measurements
    % theta_hat = estimate_theta_hat(measurements,theta_hat,k,t0,mu,b,err);
    % disp("Estimated Theta");
    % disp(theta_hat);
    
    for index = 1:rowCount
        %disp("index");
        disp(index);
        a = estimate_a(t, locations(index,:), theta_hat, k, t0);
        a = round(a,15);
       
        D_temp = estimate_d_theta(theta_hat,k,locations(index,:),t,t0);
        D_temp = round(D_temp,15);
      
        A = [A;a]; %append at last
        D_theta = [D_theta;D_temp];
        if index>1
            %update theta_hat with new measurements
    
    
            %disp(data);
            theta_hat = estimate_theta_hat(measurements(1:index,:),theta_hat,k,t0,mu,b,err);
            disp("Estimated theta in loop");
            disp(theta_hat);
        end
    
    end
        
    
    
           
    
    
    disp("Matrix A");
    disp(size(A));
    disp(A(1,1));
    
    
    % % Step 2: Calculate the distance from the origin
    % distance = sqrt(sum(initial_guess.^2));
    % 
    % % Step 3: Check if the distance exceeds the radius of 250
    % if distance > 250
    %     % Scale the initial_guess to lie on the boundary of the circle with radius 250
    %     initial_guess = 250 * initial_guess / distance;
    % end 
    % disp("Initial guess ");
    % disp(initial_guess);
    % theta_hat = estimate_theta_hat(A,measurements,initial_guess,k,t0,mu,b,err);
    
    
    
    disp("Matrix D_theta");
    disp(size(D_theta));
    disp(D_theta(1,1));
    
    %compute comp_P(p,p) with available A matrix of shape (p,2) for all
    %available timesteps
    comp_P = estimate_comp_p(A);
    %comp_P = scaleFactor * comp_P;
    disp("Complimentary P");
    disp(size(comp_P));
    %disp(comp_P(1,:));
    
    %compute CRB_theta based on estimated theta_hat, D_theta and complimentary
    %projection matrix P for all available timesteps
    CRB_theta = estimate_CRB_theta(D_theta, comp_P, sigma_e, mu);
    disp("CRB_THETA matrix");
    disp(size(CRB_theta));
    disp(CRB_theta);
    
    %compute the FIM by inverting the CRB matrix
    FIM_theta = inv(CRB_theta);
    disp("FIM matrix");
    disp(FIM_theta);
    
    %compute trace of the FIM
    FIM_trace = trace(FIM_theta);
    
    
    plotLocations(locations,source);
    
    %measure start time
    tic;
    %Finally apply the algorithm to move sensor to the source
    
    sum_crb = CRB_theta(1,1) + CRB_theta(2,2);
    del_criteria = sqrt(sum_crb);
    %del_criteria = 10;
    del_criterion_val_y = [];
    del_criterion_val_x = [];
    CRB = [];
    FIM_TR = [];
    location_error = [];
    distance_travelled = 0;
    while del_criteria > 2
        %loop starts from here
        time = measurements(:,3); % compute time from measurements available
        locations = measurements(:,1:2); %compute locations from measurements available
        concentraion = measurements(:,4);
        [rowCount, ~] = size(locations);
        plotLocations(locations,source);
        pause(1);
        %find last point of measurement
        last_point = locations(end,:);
        
        %last time of measurement
        last_time = time(end,:);
        last_concentration = concentraion(end,:);
        %get next possible destination points around this point
        velocity = 5;        % velocity in m/s
        delT = 10;             % time taken between consecutive measurements, seconds
        theta_deg = 50;       % Angular step in degrees
        
        [all_next_points,radius_next] = possible_points(last_point,velocity,delT,theta_deg,del_criteria,theta_hat,last_concentration);
        disp(all_next_points);
    
    
        %array for all uncertainty for gradient CRB
        all_uncertainty = [];
    
    
        %variable to store the current time step after detection starting from 0
        time_algo = last_time + delT;
        disp("Algo time --");
        disp(time_algo);
        
        %from all the possible points get the one that minimizes the location error
        %de_rho
        disp(CRB_theta);
        for r = 1:length(all_next_points)
            %get the point in all next possible points
            next_point = all_next_points(r,:);
    
            syms rt_1 rt_2;
            var_choice = rt_1; % compute gradient wrt which variable in next possible point
            gradient_CRB = estimate_gradient_CRB(A,theta_hat,k,next_point,t0,var_choice,measurements,comp_P,D_theta,mu,sigma_e,CRB_theta);
            scale_factor_CRB = 1e20;
            gradient_CRB = scale_factor_CRB * gradient_CRB;
            %disp(gradient_CRB);
            %sum the first two diagonal element of eachh gradient term,
            %corresponding to source coordinate, leading to square magnitude of 
            % location error vector  ,do sqrt to find del_rho
            %disp("gradient_CRB matrix");
            %disp(gradient_CRB);
            %calculate uncertainty by adding the two diagonal elements of
            %gradient
            uncertainty = gradient_CRB(1,1) + gradient_CRB(2,2);
            all_uncertainty = [all_uncertainty;uncertainty];
            
    %         sum_diagonal = CRB_theta(1,1) + CRB_theta(2,2);
    %         del_rho = sqrt(sum_diagonal);
    %         disp("del_rho");
    %         disp(del_rho);
    % 
    %         %append this del_rho in all_del_rho
    %         all_del_rho = [all_del_rho;del_rho];
        
        end
        %choose the point having minimum uncertainty i.e. opposite to the
        %direction of gradient, maximum represent steepest,minimum represent
        %lowest 
        [minuncertainty,minIndex] = min(all_uncertainty);
        next_chosen_point = all_next_points(minIndex,:);
        disp("Next chosen point is ");
        disp(next_chosen_point);
    
        distance_travelled = distance_travelled + radius_next;
    
       
        
        %now compute the meaasurement at this chosen point and update the original
        %measurements and estimate theta_hat and matrix A and D_theta and comp_P 
        %update del criteria 
        concentration_obs = getConcentration(next_chosen_point(1),next_chosen_point(2),time_algo,source);
        scaleFactor = 1e4;  % Adjust this as needed
        concentration_obs = concentration_obs * scaleFactor;
        concentration_obs = double(concentration_obs);
        %concentration_obs = round(concentration_obs,15);
        %update measurements
        measurements = [measurements; next_chosen_point(1) next_chosen_point(2) time_algo concentration_obs];
        pause(1);
        disp(measurements);
        %update theta_hat with new measurements
        theta_hat = estimate_theta_hat(measurements,theta_hat,k,t0,mu,b,err);
        
        %update A and D_theta
        a = estimate_a(time_algo, next_chosen_point, theta_hat, k, t0);
        a = round(a,15);
       
        D_temp = estimate_d_theta(theta_hat,k,next_chosen_point,time_algo,t0);
        D_temp = round(D_temp,15);
    
        A = [A;a]; %append at last
        D_theta = [D_theta;D_temp];
    
        
        
        %update comp_P
        comp_P = estimate_comp_p(A);
    
        %update CRB_theta
        CRB_theta = estimate_CRB_theta(D_theta, comp_P, sigma_e, mu);
        CRB_bounds = [CRB_theta(1,1) , CRB_theta(2,2)]
        CRB = [CRB; CRB_bounds];
    
        %find FIM trace and append to the matrix 
        %compute the FIM by inverting the CRB matrix
        %FIM_theta = inv(CRB_theta);
        %disp("FIM matrix");
        %disp(FIM_theta)
        
        %compute trace of the FIM
        %FIM_trace = trace(FIM_theta);
        %FIM_TR = [FIM_TR;FIM_trace];
        %update del_criteria with computed CRB at this point
        sum_crb = CRB_theta(1,1) + CRB_theta(2,2);
        del_criteria = sqrt(sum_crb);
        location_error = [location_error;del_criteria];
        
        disp("Updated measurements");
        disp(size(measurements));
    
        
        %append the del criterion
        del_criterion_val_y=[del_criterion_val_y;del_criteria];
        
        
        
        disp("Updated estimate new");
        disp(theta_hat);
        
        disp ("Updated del criteria");
        disp(del_criteria);
        %loop over here
    end
    
    % all_points = measurements(:,1:2);
    % disp("travelled points are");
    % disp(all_points);
    
    % End measuring time and store it in total_time
    total_time = toc;
    disp("Total system time for convergence:");
    disp(total_time);
    
    
    disp("Distance travelled after detection");
    disp(distance_travelled);
    
    disp("Distance to source");
    disp(norm(next_chosen_point-theta_hat));
     
    disp("Estimated source");
    disp(theta_hat);
    
    % Example data to be written
    filename = 'simulation_results.csv';
    method = 'CRLB';
    total_distance = distance_travelled;
    distance_to_source = norm(next_chosen_point - source);
    source_estimation_error = norm(source-theta_hat);
    
    % Write to the CSV file
    write_simulation_results_to_csv(filename, method, source, random_seed, total_time, total_distance, distance_to_source, source_estimation_error);
    pause(1);
    clearvars -except z sources random_seeds;

end
%%



    %function to plot points

%%
function plotLocations(locations,source)
    % Create a new figure
    figure;
    
    % Plot each location as a small circle
    scatter(locations(:,1), locations(:,2), 'o', 'Filled', 'MarkerEdgeColor', 'b', 'MarkerFaceColor', 'b');
    
    % Hold on to allow multiple types of plots in the same figure
    hold on;
    
    % Plot the point (-50, -50) with an 'X' marker
    plot(source(1), source(2), 'X', 'MarkerSize', 10, 'MarkerEdgeColor', 'r', 'MarkerFaceColor', 'r');

    % Define grid lines from -300 to 300 with space of 100
    grid_x = -300:100:300;
    grid_y = -300:100:300;
    
    % Plot vertical and horizontal grid lines
    for x = grid_x
        plot([x x], [-300 300], 'k:', 'LineWidth', 0.5); % 'k:' specifies a black dotted line
    end
    for y = grid_y
        plot([-300 300], [y y], 'k:', 'LineWidth', 0.5); % 'k:' specifies a black dotted line
    end

    % Set the axes limits
    axis([-300 300 -300 300]);
    
    % Set the aspect ratio of the plot to be equal, to avoid distortion
    axis equal;
    
    % Adding labels and title for clarity
    xlabel('X Coordinate');
    ylabel('Y Coordinate');
    title('Paths taken by moving sensor robot');

    % Turn on the grid (optional)
    grid on;
    
    % Hold off to finish plotting
    hold off;
end















% 
% %compute gradient of CRB
% syms rt_1 rt_2;
% var_choice = rt_2; % compute gradient wrt which variable in next possible point
% last_point = locations(end,1:2);
% rt_next =  [last_point(1)-30,last_point(2)+40]; %next possible point
% 
% %estimate gradient wrt next possible point including measurements for next
% %possible point
% gradient_CRB = estimate_gradient_CRB(A,theta_hat,k,rt_next,t0,var_choice,measurements,comp_P,D_theta,mu,sigma_e,CRB_theta);
% disp("gradient_CRB term");
% disp(gradient_CRB);
% 
% %check if the next_possible point function is working well
% center = [100, 100];  % Example center within the 300x300 grid
% velocity = 5;        % velocity in m/s
% delT = 10;             % time taken between consecutive measurements, seconds
% theta_deg = 50;       % Angular step in degrees
% 
% all_next_points = possible_points(center, velocity, delT, theta_deg);
% disp("Next Possible points");
% disp(size(all_next_points));
% disp(all_next_points);


















%function to create a circle with radius = velocity * delT around the given point and divide the circle
%using fixed value theta computing the arc length formula and getting the coordinates 
% of those points with respect to the grid size of 300,300 , clip those
% points if they lie outside the circle of radius 250,250 and origin as
% centre, now append all these points into an array and return. 


function [points,radius] = possible_points(center, velocity, delT, theta_deg,estimated_err,source,conc)
    % Function to create a circle with radius = velocity * delT around the given point
    % and divide the circle using fixed value theta (in degrees). This function computes
    % the coordinates of those points and ensures they are clipped to the grid size 300x300
    % and lie within a circle of radius 250 centered at the origin.
    % The points are then returned as an array.

    % Compute the radius of the circle based on velocity and time delta
    t_accel = delT/2; %considering uniform acceleration and deacceleration
    accel = velocity / t_accel; %maximum acceleration at half way/ delT/2 
    %radius = 0.5 * accel * (t_accel^2);% distance = 1/2(at^2) for body starting from rest
    % distance_to_source = norm(center-source);
    % 
    % if distance_to_source >= 50
    %     radius = 50;
    % else 
    %     radius = 50 * (1/conc);
    % end
    
    radius = 50;

    %initial_radius = 50;
    %radius = min(initial_radius,(initial_radius*log10(estimated_err^4)));
    %radius = floor(radius);
    %radius = floor(5 + (7.13 / (estimated_err^0.8)));
    disp("Radius value:");
    disp(radius);
    % Convert theta from degrees to radians for calculation
    theta_rad = theta_deg * pi / 180;

    % Initialize array to hold valid points
    points = [];

    % Calculate angles for dividing the circle
    angles = 0:theta_rad:2*pi;
    
    % Compute coordinates of points on the circle
    for k = 1:length(angles)
        % Angle in radians
        angle = angles(k);
        % Calculate the x and y coordinates of the point on the circle
        x = center(1) + radius * cos(angle);
        y = center(2) + radius * sin(angle);

        % Round coordinates to the nearest integer
        x = round(x);
        y = round(y);
        
        % Check if the point is within the clipping circle centered at origin with radius 250
        if sqrt((x)^2 + (y)^2) < 250
            % Append point if within bounds of both conditions
            points = [points; x, y];
        end
    end

    % Clip the points to the grid size, ensuring they stay within the 300x300 grid
    %points = min(max(points, 0), 300);
end


%function to estimate the gradient of the CRB after measurements in each next possible points with available CRB matrix for
%all timesteps, and derivaties of D_theta and A_theta calculated for all
%timesteps with respective to the perspective next point (rt_1 or rt_2) ,
%with estimated theta and next possible points from that point. 
function gradient_CRB = estimate_gradient_CRB(A,theta_hat,k,rt_next,t0,var_choice,measurements,comp_P,D_theta,mu,sigma_e,CRB_theta)

    inv_AT_A = inv(A' * A); % inverse term in gradient calculations
    D_rt = []; % gradient of the D(theta)for all timesteps
    D_T_rt = [];% gradient of the D'(theta) for all timesteps
    A_rt = [];% gradient of A(theta)for all timesteps
    A_T_rt =[];% gradient of A'(theta) for all timesteps
    time = measurements(:,3); % compute time from measurements available
    locations = measurements(:,1:2); %compute locations from measurements available
    [rowCount, ~] = size(locations);
    %loop for all the measurements and calculate gradient terms only for all
    %measurements
    for index = 1:rowCount
        [D_rt_temp, D_T_rt_temp, A_rt_temp, A_T_rt_temp]= estimate_gradient_terms(theta_hat, k,rt_next,time(index,:),t0,var_choice);% within that timestep = estimate_gradient_terms(rho, k_val, rt, t_val,t0_val,var_choice);
        D_rt = [D_rt;round(D_rt_temp,15)]; % append to row
        D_T_rt = [D_T_rt,round(D_T_rt_temp,15)]; %append to column
        A_rt = [A_rt;round(A_rt_temp,15)]; % append to next row
        A_T_rt = [A_T_rt,round(A_T_rt_temp,15)]; %append to column
    end
    
%     disp("Sizes of each gradient term");
%     disp(D_rt);
%     disp(size(D_T_rt));
%     disp(size(A_rt));
%     disp(size(A_T_rt));
    %now compute 4 different terms and add and subtract them accoring to
    %forumla
    k1 = (D_T_rt * comp_P * D_theta);
    k2 = (D_theta'*comp_P*D_rt);
    k3 = (D_theta' * comp_P *A_rt *inv_AT_A *A' * D_theta);
    k4 = (D_theta' * A * inv_AT_A * A_T_rt * comp_P * D_theta);
    second_term = k1 + k2 - k3 - k4;
%     disp("Second term");
%     disp (second_term);
    
    %gradient_CRB = (mu^2/sigma_e^2)*CRB_theta*second_term * CRB_theta;
    gradient_CRB = second_term;
  
end









%function to estimate theta_hat with maximum likelihood estimation
function theta_hat = estimate_theta_hat(data,last_theta,k,t0,mu,b,err)
    x = [mu;b]; 
    %y = (A * x) + err;
    %disp(y(41));
    % disp("Size of y for theta estimation");
    % disp(size(y));
    % disp("Size of A for theta estimation");
    % disp(size(A));
    %disp(y(1));
    y = data(:,4);
    m = 1;
    p = size(data,1); % Assuming 'y' is (m*p)-dimensional

    disp("Size of P for theta estimation");
    disp(p);
    rt_k = data(:,1:2);
    t_k = data(:,3);
    theta = optimvar('theta', 2, 'LowerBound', [-300, -300], 'UpperBound', [300, 300]);
    %theta = optimvar('theta', 2);
    % Define the circular constraint
    circleConstraint = theta(1)^2 + theta(2)^2 <= 250^2;
    %circleConstraint = fcn2optimexpr(@circleConstraint, theta);


    %out = optimexpr(size(p),1);
    %obj = fcn2optimexpr(@objfunx,y, theta,k, rt_k, t0,p,t_k);
    obj = fcn2optimexpr(@objfunx,y,theta,p,x,err,rt_k,t_k,k,t0);
    prob = optimproblem('Objective',obj);
    %prob.Constraints.circleCon = circleConstraint;
    prob.Constraints.constr = circleConstraint;
    %prob.Constraints.circleCon = fcn2optimexpr(@circleConstraint, theta);


    prob.Objective = -obj;
    
    

    % Define the initial point for 'theta'
    x0 = struct('theta', last_theta); % passed as array of shape 1*2
   % options = optimoptions('fmincon','Optimality Criteria', '1e-6');
    %old_options = optimoptions(@fmincon, 'Algorithm', 'sqp','OptimalityTolerance', 1e-06);
    %fminunc_options = optimoptions(@fminunc, 'Algorithm', 'quasi-newton', 'OptimalityTolerance', 1e-6);
    %options = optimoptions(@fminunc,old_options);
    % Define options for fmincon
    %options = optimoptions('fmincon', 'Algorithm', 'sqp', 'OptimalityTolerance', 1e-6);
    %options = optimoptions(@fminunc, 'Algorithm', 'quasi-newton', 'OptimalityTolerance', 1e-6);

    %show(prob)
    %[sol, fval] = solve(prob, x0, 'Options', options);
    [sol, fval] = solve(prob, x0);
    %disp(sol.theta);
    theta_hat = sol.theta;
    
end






% Function to compute the objective value from equation (11)
function val = objfunx(y,theta,p,x,err,rt_k,t_k,k,t0)
    
    % Compute 'a' as the first column of A(theta) using equation (6)
   % a = computeAFirstColumn(theta, k, rt_k, t0, p,t_k);
        % and that you have a vector t_k of the same length with the corresponding times
    a = zeros(p, 1);
    % 
    for i = 1:p
        distance = norm(rt_k(i,:) - theta'); % Calculate the distance ||r_i - rho||
        a(i) = (1 / (4 * pi * k * distance)) * erfc( distance/ (2* sqrt(k * (t_k(i) - t0))));
    end
    
    
    %a = zeros(p,1);
    % 'u' is a vector of ones
    u = ones(p, 1);

    %y = [a,u] * x + err;

    % Compute the function value for equation (11)
    %val = ((y' * a - m*p)^2 / ((a' * a) - m*p) - (u' * y)^2 / (u' * a));
    numerator = ((y'*a)-(1/p) * (u'*y) * (u'*a));
    denominator = ((a'* a) - ((1/p) * (u'*a)^2));
    val = (numerator^2)/denominator;
end


function [c, ceq] = circleConstraint(theta)
    % Nonlinear inequality constraints
    c = theta(1)^2 + theta(2)^2 - 250^2;  % c <= 0 constraint (inside the circle radius 250)
    % Nonlinear equality constraints
    ceq = [];  % No equality constraints
end




%function to compute concetration at given location and time based on the
%sensor model with fixed single source
function concentration = getConcentration(x, y, t,source)
    mu = 1; % Strength of the source (kg/sec)
    k = 25; % Diffusivity (m^2/sec)
    %rho = [-50, -50]; % Source location
    rho = source;
    r = [x, y]; % Sensor location
    %r_minus_rho = r - rho;
    distance = norm(r - rho);
    bias = 10^-4; % sensor bias value
    error_sd = 10^-6;
    error = error_sd * randn();
    t_0 = -100;

    % Avoid division by zero when calculating concentration
    if distance == 0
        concentration = Inf;
    else
        % Time since the start (assuming t_0 is 0)
        t_minus_t0 = t - t_0;

        % Use the complementary error function to calculate concentration
        concentration = ((mu / (4 * pi * k * distance)) * erfc(distance / (2 * sqrt(k * t_minus_t0)))) + bias + error;
    end
end






%function to compute the gradient terms only for a given time step
function [D_rt_sub,D_T_rt_sub,A_rt_sub, A_T_rt_sub] = estimate_gradient_terms(rho, k_val, rt, t_val,t0_val,var)
    syms chi v k t0 rt_1 rt_2 t    % Declare symbolic variables, var_choice is either rt_1 or rt_2
    var_choice = var;
    r_t_norm = sqrt((rt_1 - chi)^2 + (rt_2 - v)^2);  % Euclidean norm of r(t) - rho
    
    % Equation 6 for A(theta) for single time step 't', (1 * 2) shape in
    % float, scalar, we can say this a(theta), not including u
    a = (1 / (4 * pi * k * r_t_norm)) * erfc(r_t_norm / (2 * sqrt(k * (t - t0))));
    
    % Derivatives
    f_chi = diff(a, chi);
    f_v = diff(a, v);
    f_k = diff(a, k);
    f_t0 = diff(a, t0);
    
    
    D_chi= diff(f_chi,var_choice);
    D_v = diff(f_v,var_choice);
    D_k = diff(f_k,var_choice);
    D_t0 = diff(f_t0,var_choice);

    %now in single matrix
    D_rt1 = [D_chi,D_v, D_k, D_t0]; % gradient term for D(theta) wrt rt1
    D_T_rt1 = D_rt1'; % gradient term for D'(theta) wrt rt1

    %now compute for matrix A(theta)
    f_a = diff(a,var_choice);
    A_rt1 = [f_a, 0]; % gradient term for A(theta), 0 since partial derivative of 1 is 0
    A_T_rt1 = A_rt1'; %gradient term for A'(theta)
    
    %gradient_terms_sym = [D_rt1, D_T_rt1, A_rt1, A_T_rt1];
    D_rt_sub = subs(D_rt1, [chi, v, k, t0, t, rt_1, rt_2], [rho(1), rho(2), k_val,t0_val, t_val, rt(1), rt(2)]);
    D_T_rt_sub = subs(D_T_rt1, [chi, v, k, t0, t, rt_1, rt_2], [rho(1), rho(2), k_val,t0_val, t_val, rt(1), rt(2)]);
    A_rt_sub = subs(A_rt1, [chi, v, k, t0, t, rt_1, rt_2], [rho(1), rho(2), k_val,t0_val, t_val, rt(1), rt(2)]);
    A_T_rt_sub = subs(A_T_rt1, [chi, v, k, t0, t, rt_1, rt_2], [rho(1), rho(2), k_val,t0_val, t_val, rt(1), rt(2)]);

end






%function to compute CRB_theta for all avaialble time steps with estimated
%D_theta, comp_P,
function CRB_theta = estimate_CRB_theta(D, comp_P, sigma_e, mu)
    mult_mat = D' * comp_P * D;
    %disp(mult_mat)
    inv_mat = inv(D'*comp_P *D);
    %disp("Inverse matrix in CRB CALC");
    %disp(inv_mat);
    b = ((sigma_e^2) / (mu^2));
    %disp("B value in CRB CALC");
    %disp(b);
    CRB_theta =  b * inv_mat;
end







%function to compute complimentary projection matrix for all  available timesteps
%with estimated rho
function comp_p = estimate_comp_p(a) 
    %disp(a);
    find_inv = a' * a;
    %disp(find_inv);
    inv_a = inv(a'*a);
    %disp(inv_a)
    p = a * inv_a * a';
   % disp("P_val inside comp estimation");
    %disp(p);
    comp_p = eye(size(p)) - p;
end






%function to compute D_theta for individuate timestep ofc, 
function D_theta = estimate_d_theta(rho, k_val, rt, t_val,t0_val)
    syms chi v k t0 rt_1 rt_2 t   % Declare symbolic variables

    r_t_norm = sqrt((rt_1 - chi)^2 + (rt_2 - v)^2);  % Euclidean norm of r(t) - rho
    
    % Equation 6 for A(theta) for single time step 't', (1 * 2) shape in
    % float, scalar, we can say this a(theta), not including u
    a = (1 / (4 * pi * k * r_t_norm)) * erfc(r_t_norm / (2 * sqrt(k * (t - t0))));
    
    % Derivatives
    f_chi = diff(a, chi);
    f_v = diff(a, v);
    f_k = diff(a, k);
    f_t0 = diff(a, t0);

    D_theta_sym = [f_chi, f_v, f_k, f_t0];  % Symbolic results

    % Substituting chi, v, k, t, rt_1, and rt_2 after computing derivatives

    %D_theta = [f_chi f_v f_k f_t0];
    D_theta = subs(D_theta_sym, [chi, v, k, t0, t, rt_1, rt_2], [rho(1), rho(2), k_val,t0_val, t_val, rt(1), rt(2)]);
end







%function to compute a , for individual timestep ofc
function a = estimate_a(t, rt, rho, k, t0)
    chi = rho(1); %first element along x
    v = rho(2); %second element along y
    r_t_norm = sqrt((rt(1) - chi)^2 + (rt(2) - v)^2);  % Euclidean norm of r(t) - rho

    %Equation 6 for A(theta) for single time step 't', (1 * 2) shape in
    %float, scaler , we can say this a(theta)
    a = [(1 / (4 * pi * k * r_t_norm)) * erfc(r_t_norm / (2* sqrt(k * (t - t0)))), 1];
end


function write_simulation_results_to_csv(filename, method, source, random_seed, total_time, total_distance, distance_to_source, source_estimation_error)
    % Check if the CSV file exists
    file_exists = isfile(filename);

    % Open the file in append mode
    fid = fopen(filename, 'a');

    % If the file does not exist, create it and write the headers
    if ~file_exists
        % Write headers to the file
        fprintf(fid, 'Method,Source_X,Source_Y,Random_Seed,Total_Time_Taken,Total_Distance_Travelled,Distance_to_Source,Source_Estimation_Error\n');
    end

    % Write the new data row (without brackets)
    fprintf(fid, '%s,%.2f,%.2f,%d,%.4f,%.4f,%.4f,%.4f\n', method, source(1), source(2), random_seed, total_time, total_distance, distance_to_source, source_estimation_error);

    % Close the file
    fclose(fid);
end