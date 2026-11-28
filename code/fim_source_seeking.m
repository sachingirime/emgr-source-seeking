clear;
clc;
%%
% -50,-50 - initial 100,100 , theta = 30
%-90,-90 - initial 1,1 , theta = 50

% Define 10 different source positions
sources = [
    %[70, 40];    % Quadrant I
    %[56, 48];   % Quadrant II
    %[10, 95];  % Quadrant III
    %[-85, -70];   % Quadrant IV
   % [75, 40];    % Quadrant I
    %[-60, 35];   % Quadrant II
    %[-47, -69];  % Quadrant III
    %[-42, 85];   % Quadrant IV
    %[42, 73];    % Quadrant I
    [%60, 50];   % Quadrant II
    [-60,66];];

% Define 10 different 2-digit random seeds
random_seeds = [42];

% Loop over each source and random seed
for z = 1:1

    % Set the current source and random seed
    source = sources(z, :);
    random_seed = random_seeds(z);
    %random_seed = 18;
    %source = [-50,-50];
    rng(random_seed);

    initial_guess = [100,100];
    
    
    %rho = [90,-90]; % how do you define it for the first time in stochastic problem ? (assumed unknown)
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
        disp(['x: ', num2str(x), ' y: ', num2str(y), ' theta_circle: ', num2str(theta_circle)]);
    
        %disp([x,y]);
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
        measurements = [measurements; x,y,t,y_temp];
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
%%
    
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
    FIM_theta = FIM_theta(1:2, 1:2);
    disp("FIM matrix");
    disp(FIM_theta);
    
    %compute trace of the FIM
    FIM_trace = trace(FIM_theta);
    
    %compute the gramians for the location location of measurement / first
    %measurement before algorithm starts
    
    % Define a small perturbation size
    epsilon = 0.01;
    
    last_gramian = zeros(2,2);
    location_algo_start = measurements(end,1:2);
    
    
    time_last = measurements(end,3);
    disp("Time Start of Algo:");
    disp(time_last);
    
     %compute the gramian at this point 
    % Get the perturbed sensor readings at this point
    [sensor_plus_x, sensor_minus_x, sensor_plus_y, sensor_minus_y] = get_perturbed_readings(location_algo_start(1), location_algo_start(2), epsilon,time_last,mu,b,sigma_e,theta_hat,k,t0);
    
    % Calculate the differences for Phi_epsilon
    phi_epsilon_x = sensor_plus_x - sensor_minus_x;  % Difference in x-direction
    phi_epsilon_y = sensor_plus_y - sensor_minus_y;  % Difference in y-direction
    
    
    % Construct the Phi_epsilon matrix (2D vector for x and y perturbations)
    phi_epsilon = [phi_epsilon_x; phi_epsilon_y];
    disp("phi_epsilon");
    disp(phi_epsilon);
    
    % Calculate the empirical observability Gramian for this point
    gramian = calculate_single_step_gramian(phi_epsilon, epsilon);
    
    last_gramian = gramian;
    
    
    
    
    plotLocations(locations,source);
    
    %Finally apply the algorithm to move sensor to the source
    
    %measure start time
    
    tic;
    
    % sum_crb = CRB_theta(1,1) + CRB_theta(2,2);
    % del_criteria = sqrt(sum_crb);
    
    sum_FIM = FIM_theta(1,1) + FIM_theta(2,2);
    del_criteria = sqrt(1/sum_FIM);
    
    % sum_gramian = gramian(1,1) + gramian(2,2);
    % del_criteria =(1e10*sum_gramian);
    % current_location = locations(end);
    % del_criteria = norm(current_location - theta_hat);
    %del_criteria = 10;
    del_criterion_val_y = [];
    del_criterion_val_x = [];
    CRB = [];
    FIM_TR = [];
    location_error = [];
    
    %store the FIM matrix and gramian metrix for selected points
    all_FIM = {};
    all_gramians = {};
    
    %epsilon = 0.001;
    %last_gramian = zeros(2,2);
    distance_travelled = 0;
    location_plot = [];
    
    while del_criteria > 0.1
        %loop starts from here
        time = measurements(:,3); % compute time from measurements available
        locations = measurements(:,1:2); %compute locations from measurements available
        concentraion = measurements(:,4);
        [rowCount, ~] = size(locations);
        % plotLocations(locations);
        location_plot = [location_plot;locations];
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
        %disp(all_next_points);
    
    
        %array for all uncertainty for gradient CRB
        all_uncertainty = [];
    
        %create an array for trace of FIM
        all_trace = [];
    
        time_algo = last_time;
        %variable to store the current time step after detection starting from 0
        %time_algo = last_time + delT;
        disp("Algo time --");
        disp(time_algo);
    
        det_gramian = [];
        det_FIM = [];
    
        %gramains = [];
        %FIMs = [];
    
        gramian_trace = [];
        
        unobs_gramian = [];
    
        min_svd_gramian = [];
        max_eig_gramian = [];
        meas_temp = zeros(length(all_next_points),4);
    
        %from all the possible points get the one that minimizes the location error
        %de_rho
        disp(CRB_theta);
        for r = 1:length(all_next_points)
            %get the point in all next possible points
            next_point = all_next_points(r,:);
            location_plot = [location_plot;next_point];
    
            %read the measurement for next point with same next time 
            concentration_next = getConcentration(next_point(1),next_point(2),time_algo,source);
            % now we need to compute the CRB for each of these points so need
            % to carry out all the operation with some temp variables
    
            %scaleFactor = 1e4;  % Adjust this as needed
            scaleFactor = 1e4;
            concentration_next = concentration_next * scaleFactor;
            concentration_next = double(concentration_next);
            %concentration_obs = round(concentration_obs,15);
    
           %  % Get the perturbed sensor readings at this point
           %  [sensor_plus_x, sensor_minus_x, sensor_plus_y, sensor_minus_y] = get_perturbed_readings(next_point(1), next_point(2), epsilon,time_algo,mu,b,sigma_e,theta_hat,k,t0);
           % 
           %  % Calculate the differences for Phi_epsilon
           %  phi_epsilon_x = sensor_plus_x - sensor_minus_x;  % Difference in x-direction
           %  phi_epsilon_y = sensor_plus_y - sensor_minus_y;  % Difference in y-direction
           % 
           %  % Construct the Phi_epsilon matrix (2D vector for x and y perturbations)
           %  phi_epsilon = [phi_epsilon_x; phi_epsilon_y];
           % 
           %  % Calculate the empirical observability Gramian for this point
           %  gramian_temp = calculate_single_step_gramian(phi_epsilon, epsilon);
           % % gramian_temp = 1e12 * gramian_temp;
           %  gramian_temp = gramian_temp + last_gramian;
           %  gramian_det = det(gramian_temp);
           %  det_gramian = [det_gramian;gramian_det];
    
            %store the gramian in gramians metrices
           % gramians = [gramians;gramian];
    
             %compute trace of gramian 
            %gramian = gramian * 1e12;
            % eig_gramian = eig(gramian_temp);
            % %compute the svd for the local gramians
            % svd_gramian_temp = svd(gramian_temp);
            % min_svd = min(svd_gramian_temp);
            % min_svd_inv = 1/min_svd;
            % min_svd_gramian = [min_svd_gramian;min_svd_inv];
            % 
            % max_eig = max(eig_gramian);
            % max_eig_inv = 1 / max_eig;
            % max_eig_gramian = [max_eig_gramian;max_eig_inv];
    
    
           
    
            % min_eig = min(eig_gramian);
            % min_inv= 1/min_eig;
            % unobs_gramian = [unobs_gramian;min_inv];
            % %svd_gramian = [svd_gramian;svd_gramian_temp];
            % 
            % %max_eig = max(eig_gramian);
            % %unobs_gramian = [unobs_gramian;max_eig];
            % 
            % %disp("Eigne of Gramian");
            % %disp(gramian_tr);
            % 
            % gramian_tr = trace(gramian_temp);
            % gramian_trace = [gramian_trace;gramian_tr];
            % 
            % Print the Gramian matrix and its determinant
            %disp('Empirical Observability Gramian:');
            %disp(gramian);
            %disp(['Gramian Determinant: ', num2str(det(gramian))]);
            %det_gramian = [det_gramian;gramian_det * 1e20]
    
            %esimate a for each point
            next_point_a = estimate_a(time_algo, next_point, theta_hat, k, t0);
            next_point_a = round(next_point_a,15);
    
    
    
            %update measurements
            meas_temp(r,:) = [next_point(1) next_point(2) time_algo next_point_a(1)];
            measurements_temp = [measurements; next_point(1) next_point(2) time_algo concentration_next];
            pause(1);
            %disp(measurements);
            %update theta_hat with new measurements
            theta_hat_temp = estimate_theta_hat(measurements_temp,theta_hat,k,t0,mu,b,err);
    
            %update A and D_theta
            a_temp = estimate_a(time_algo, next_point, theta_hat_temp, k, t0);
            a_temp = round(a_temp,15);
    
            D_temp_temp = estimate_d_theta(theta_hat_temp,k,next_point,time_algo,t0);
            D_temp_temp = round(D_temp_temp,15);
    
            A_temp = [A;a_temp]; %append at last
            D_theta_temp = [D_theta;D_temp_temp];
    
    
    
            %update comp_P
            comp_P_temp = estimate_comp_p(A_temp);
    
            %update CRB_theta
            CRB_theta_temp = estimate_CRB_theta(D_theta_temp, comp_P_temp, sigma_e, mu);
            %CRB_theta_temp = scaleFactor * CRB_theta_temp;
            %CRB_bounds_temp = [CRB_theta_temp(1,1) , CRB_theta_temp(2,2)]
            %CRB_temp = [CRB; CRB_bounds];
    
            %find FIM trace and append to the matrix 
            %compute the FIM by inverting the CRB matrix
            FIM_theta_temp = inv(CRB_theta_temp);
    
            %use a submatrix 2*2 matrix to see if that is enough information
            FIM_theta_temp = FIM_theta_temp(1:2, 1:2);
            %disp("FIM matrix");
            %disp(FIM_theta)
    
            %compute trace of the FIM
            FIM_trace_temp = trace(FIM_theta_temp);
            all_trace = [all_trace;FIM_trace_temp];
           
            %compute determinant of FIM and store
           % FIM_det = det(FIM_theta_temp);
           % det_FIM = [det_FIM;FIM_det];
    
            %store the FIM in FIMs matrix
            %FIMs = [FIMS;FIM_theta_temp];
    
            %increase the algo_time
            time_algo = time_algo + delT;
    
            %syms rt_1 rt_2;
            %var_choice = rt_1; % compute gradient wrt which variable in next possible point
            %gradient_CRB = estimate_gradient_CRB(A,theta_hat,k,next_point,t0,var_choice,measurements,comp_P,D_theta,mu,sigma_e,CRB_theta);
            %scale_factor_CRB = 1e20;
            %gradient_CRB = scale_factor_CRB * gradient_CRB;
            %disp(gradient_CRB);
            %sum the first two diagonal element of eachh gradient term,
            %corresponding to source coordinate, leading to square magnitude of 
            % location error vector  ,do sqrt to find del_rho
            %disp("gradient_CRB matrix");
            %disp(gradient_CRB);
            %calculate uncertainty by adding the two diagonal elements of
            %gradient
            %uncertainty = gradient_CRB(1,1) + gradient_CRB(2,2);
            %all_uncertainty = [all_uncertainty;uncertainty];
    
    %         sum_diagonal = CRB_theta(1,1) + CRB_theta(2,2);
    %         del_rho = sqrt(sum_diagonal);
    %         disp("del_rho");
    %         disp(del_rho);
    % 
    %         %append this del_rho in all_del_rho
    %         all_del_rho = [all_del_rho;del_rho];
    
        end
      
    
        %at the end of each loop plot between determinant of FIM and
        %determinant of gramian 
    
    % % Generate x-axis based on the length of det_FIM
        % x_axis = 1:length(det_FIM);  % Use the length of det_FIM for the x-axis
        % 
        % % Create the plot
        % figure;  % Open a new figure window
        % 
        % % Plot the det_FIM values on the left y-axis
        % yyaxis left;
        % plot(x_axis, all_trace, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'Color', [0 0.4470 0.7410], 'DisplayName', 'det FIM');
        % ylabel('det FIM (Large Values)');  % Label for left y-axis
        % 
        % % Set the y-axis to log scale if needed
        % set(gca, 'YScale', 'log');  % Optional: Use log scale for better readability of large values
        % 
        % % Plot the det_gramian values on the right y-axis
        % yyaxis right;
        % plot(x_axis, gramian_trace, '-s', 'LineWidth', 2, 'MarkerSize', 8, 'Color', [0.8500 0.3250 0.0980], 'DisplayName', 'det Gramian');
        % ylabel('det Gramian (Small Values)');  % Label for right y-axis
        % 
        % % Add x-axis label and title
        % xlabel('X Axis');
        % title('Plot of det FIM and det Gramian with Two Y-Axes');
        % 
        % % Add a legend (optional, but might need to manually manage positions)
        % legend('det FIM', 'det Gramian');
        % 
        % % Set grid for better readability
        % grid on;
    %   %choose the point having minimum uncertainty i.e. opposite to the
    %     %direction of gradient, maximum represent steepest,minimum represent
    %     %lowest 
    % 
    %    trace for fim
        [maxTrace,maxIndex] = max(all_trace);
        next_chosen_point = all_next_points(maxIndex,:);
        location_plot = [location_plot;next_chosen_point];
    %    disp("Next chosen point is ");
     %   disp(next_chosen_point);
    
    
    %     % trace for gramians
    %     disp(gramian_trace);
    %     disp(all_next_points);
    %     [maxTrace,maxIndex] = max(gramian_trace);
    %     next_chosen_point = all_next_points(maxIndex,:);
    %     disp("Next chosen point is ");
    %     disp(next_chosen_point);
    
    
           %selection condition 
    %     B = [];
    %     tol = 1e-15;
    %     for q = 1:length(min_svd_gramian)
    %         if min_svd_gramian(q) < 1/tol
    %             B = [B;1];
    %         else
    %             B = [B;0];
    %         end
    %     end
    %     %choose the valid index i.e having 1 from B , then choose a point
    %     %having minimum value for inverse of svd 
    %     valid_indices = find(B==1);
    %     current_point_a = estimate_a(time_algo,last_point , theta_hat, k, t0);
    %     current_point_a = round(current_point_a,15);
    %    % dy = meas_temp(:,4) - (measurements(end)*ones(length(det_gramian),1)) ;
    %      dy = meas_temp(:,4) - (current_point_a(1)*ones(length(det_gramian),1)) ;
    % 
    % 
    %     if ~isempty(valid_indices)
    %         %filtered_svd_gramian = min_svd_gramian(valid_indices);
    %         filtered_svd_gramian = min_svd_gramian(valid_indices).*(-dy(valid_indices));
    %         filtered_points = all_next_points(valid_indices, :); % Select the entire row (x, y)
    % 
    %         % Find the minimum value in filtered_svd_gramian
    %         [~, select_index] = min(filtered_svd_gramian);
    % 
    %         % Now select the (x, y) point at the corresponding valid index
    %         next_chosen_point = filtered_points(select_index, :); % Select the whole row (x, y)
    %         disp('unobs index chosen')
    %     else
    %         % No valid index with minimum inverse singular value greater than tol
    %         %         [~, select_index] = max(max_eig_gramian);
    %         %         next_chosen_point = all_next_points(select_index, :); % Select the whole row (x, y)
    %         %         disp('max eig inv chosen')
    % 
    %         %[~, select_index] = max(-log(real(det_gramian)).*(dy+1e-6));
    %         [~, select_index] = max(-log(real(det_gramian)).*(dy));
    %         %[~, select_index] = max(-log(real(det_gramian)));
    %         next_chosen_point = all_next_points(select_index, :); % Select the whole row (x, y)
    %         disp('max -log(det(W)) chosen');
    % %         disp(dy)
         %   disp(log(real(det_gramian)).*(dy+1e-6));
            %disp(log(real(det_gramian)).*(dy+1e-6))
    
        %end
        disp("Next chosen point is ");
        disp(next_chosen_point);
        % %compute distance travelled for FIM
        % d1 = (pi/180) * (360-theta_deg);
        % x_1= next_chosen_point(1);
        % y_1 = next_chosen_point(2);
        % p2 = all_next_points(end,:);
        % x_2 = p2(1);
        % y_2 = p2(2);
        % d2 = acos(((x_1*x_2)+(y_1*y_2))/radius_next^2) * radius_next;
        % distance_travelled = distance_travelled + (radius_next + d1 + d2);
        % Compute distance travelled for FIM
        d1 = (pi/180) * (360-theta_deg);
        x_1 = next_chosen_point(1);
        y_1 = next_chosen_point(2);
        p2 = all_next_points(end,:);
        x_2 = p2(1);
        y_2 = p2(2);
        
        % Clamp the value inside acos to prevent complex results
        cosine_value = ((x_1*x_2) + (y_1*y_2)) / radius_next^2;
        cosine_value = min(1, max(-1, cosine_value));  % Ensure cosine_value is within [-1, 1]
        
        d2 = acos(cosine_value) * radius_next;
        
        % Update total distance travelled
        distance_travelled = distance_travelled + (radius_next + d1 + d2);
        
    
    
    
    
    
    %     %unobs index for gramian
    %     disp(unobs_gramian);
    %     
    %     unobs_gramian = real(unobs_gramian);
    %     disp(unobs_gramian);
    %     disp(all_next_points);
    %     [minObs,minIndex] = min(unobs_gramian);
    %     next_chosen_point = all_next_points(minIndex,:);
    %     disp("Next chosen point is ");
    %     disp(next_chosen_point);
    % 
    
        % 
        % %Check for -inf or NaN in unobs_gramian
        % disp("unobs index");
        % disp(unobs_gramian);
        % disp(all_next_points);
        % invalid_indices = isinf(unobs_gramian) | isnan(unobs_gramian);
        % 
        % % Remove the invalid values from both arrays
        % unobs_gramian_cleaned = unobs_gramian(~invalid_indices);
        % all_next_points_cleaned = all_next_points(~invalid_indices, :);  % Ensure it removes the corresponding (x, y) points
        % [maxTrace,maxIndex] = min(unobs_gramian_cleaned);
        % %disp("all next points ");
        % %disp(all_next_points_cleaned);
        % next_chosen_point = all_next_points_cleaned(maxIndex,:);
        % disp("Next chosen point is ");
        % disp(next_chosen_point);
    
    
    
    
    %     [maxDet,maxIndex] = max(det_gramian);
    %     next_chosen_point = all_next_points(maxIndex,:);
    %     disp("Next chosen point is ");
    %     disp(next_chosen_point);
    
    
    
        %now compute the meaasurement at this chosen point and update the original
        %measurements and estimate theta_hat and matrix A and D_theta and comp_P 
        time_algo = time_algo + delT;
        %update del criteria 
        concentration_obs = getConcentration(next_chosen_point(1),next_chosen_point(2),time_algo,source);
        scaleFactor = 1e4;  % Adjust this as needed
        concentration_obs = concentration_obs * scaleFactor;
        concentration_obs = double(concentration_obs);
        %concentration_obs = round(concentration_obs,15);
        %update measurements
        measurements = [measurements; next_chosen_point(1) next_chosen_point(2) time_algo concentration_obs];
        pause(1);
        %disp(measurements);
        %update theta_hat with new measurements
        theta_hat = estimate_theta_hat(measurements,theta_hat,k,t0,mu,b,err);
        
        %A_temporary = A;
    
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
        %compute the FIM and by inverting the CRB matrix, store in all_FIM
        FIM_theta = inv(CRB_theta);
        FIM_theta = FIM_theta(1:2, 1:2);
    
    
        all_FIM{end+1} = FIM_theta;  % Use cell array indexing to store each matrix
    
        %disp("FIM matrix");
        %disp(FIM_theta)
    
        %compute trace of the FIM
        FIM_trace = trace(FIM_theta);
        FIM_TR = [FIM_TR;FIM_trace];
        plotLocations(location_plot,source);
    
    
        % %compute the gramian at this point 
        % % Get the perturbed sensor readings at this point
        % [sensor_plus_x, sensor_minus_x, sensor_plus_y, sensor_minus_y] = get_perturbed_readings(next_chosen_point(1), next_chosen_point(2), epsilon,time_algo,mu,b,sigma_e,theta_hat,k,t0);
        % 
        % % Calculate the differences for Phi_epsilon
        % phi_epsilon_x = sensor_plus_x - sensor_minus_x;  % Difference in x-direction
        % phi_epsilon_y = sensor_plus_y - sensor_minus_y;  % Difference in y-direction
        % 
        % 
        % % Construct the Phi_epsilon matrix (2D vector for x and y perturbations)
        % phi_epsilon = [phi_epsilon_x; phi_epsilon_y];
        % %disp("phi_epsilon");
        % %disp(phi_epsilon);
        % 
        % % Calculate the empirical observability Gramian for this point
        % gramian = calculate_single_step_gramian(phi_epsilon, epsilon);
        % gramian_det = det(gramian);
        % 
        % disp("Gramian for next selected point");
        % disp(gramian);
        % disp("SVD follows next");
        % disp(svd(gramian));
        % temp_gramian = gramian;
        % gramian = last_gramian + temp_gramian;
        % last_gramian = temp_gramian;
        % 
        % %store gramian 
        % all_gramians{end+1} = gramian;
    
        %store the gramian in gramians metrices
       % gramians = [gramians;gramian];
        % 
        %  %compute trace of gramian 
        % gramian_tr= trace(gramian);
        % gramian_trace = [gramian_trace;gramian_tr];
        % 
        % % Print the Gramian matrix and its determinant
        % disp('Empirical Observability Gramian:');
        % disp(gramian);
        % disp(['Gramian Determinant: ', num2str(det(gramian))]);
    
    
        %update del_criteria with computed CRB at this point, with FIM 
        %sum_crb = CRB_theta(1,1) + CRB_theta(2,2);
        %del_criteria = sqrt(sum_crb);
    
        sum_FIM = FIM_theta(1,1) + FIM_theta(2,2);
        del_criteria = sqrt(1/sum_FIM);
    
    
        %sum_gramian = gramian(1,1) + gramian(2,2);
        %del_criteria = (1e10*sum_gramian);
    
        
       % del_criteria = norm(next_chosen_point - theta_hat);
    
        location_error = [location_error;del_criteria];
    
        %disp("Updated measurements");
        %disp(size(measurements));
    
    
        %append the del criterion
        del_criterion_val_y=[del_criterion_val_y;del_criteria];
    
    
    
        disp("Updated estimate new");
        disp(theta_hat);
    
        disp ("Updated del criteria");
        disp(del_criteria);
        %loop over here
    end
    
    all_points = measurements(:,1:2);
    disp("travelled points are");
    disp(all_points);
    
    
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
    % 
    
    % Example data to be written
    filename = 'simulation_results.csv';
    method = 'FIM';
    total_distance = distance_travelled;
    distance_to_source = norm(next_chosen_point - source);
    source_estimation_error = norm(source-theta_hat);
    
    % Write to the CSV file
    write_simulation_results_to_csv(filename, method, source, random_seed, total_time, total_distance, distance_to_source, source_estimation_error);
    pause(1);
    clearvars -except z sources random_seeds;
end

%%
disp(size(all_gramians));
disp(size(all_FIM));

disp(all_gramians{1});
disp(all_FIM{1});
%%


%%
num_elements = length(all_FIM);
% Initialize arrays to store eigenvalue, condition numbers, and determinants
eigenvalue_diff = zeros(1, num_elements);
cond_FIM = zeros(1, num_elements);
cond_gramians = zeros(1, num_elements);
det_FIM = zeros(1, num_elements);
det_gramians = zeros(1, num_elements);

for i = 1:num_elements
    % Eigenvalue comparison (difference between largest eigenvalues)
    eigen_FIM = eig(all_FIM{i});
    eigen_gramian = eig(all_gramians{i});
    eigenvalue_diff(i) = max(abs(eigen_FIM - eigen_gramian));
    
    % Compute condition numbers
    cond_FIM(i) = cond(all_FIM{i});
    cond_gramians(i) = cond(all_gramians{i});
    
    % Compute determinants
    det_FIM(i) = det(all_FIM{i});
    det_gramians(i) = det(all_gramians{i});
end

% Plot eigenvalue differences
figure;
semilogy(1:num_elements, eigenvalue_diff, '-o');
title('Eigenvalue differences between FIM and gramians');
xlabel('Element Index');
ylabel('Eigenvalue Difference (Log Scale)');

% Plot condition numbers
figure;
semilogy(1:num_elements, cond_FIM, '-o', 'DisplayName', 'Cond of FIM');
hold on;
semilogy(1:num_elements, cond_gramians, '-x', 'DisplayName', 'Cond of gramians');
title('Condition numbers of FIM and gramians (Log Scale)');
xlabel('Element Index');
ylabel('Condition Number (Log Scale)');
legend;
hold off;

% Plot determinants
figure;
semilogy(1:num_elements, det_FIM, '-o', 'DisplayName', 'Det of FIM');
hold on;
semilogy(1:num_elements, det_gramians, '-x', 'DisplayName', 'Det of gramians');
title('Determinants of FIM and gramians (Log Scale)');
xlabel('Element Index');
ylabel('Determinant (Log Scale)');
legend;
hold off;
%%

%%
% Initialize arrays to store condition numbers and inequality checks
condition_FIM = zeros(1, num_elements);
condition_gramians = zeros(1, num_elements);
inequality_holds_lower = zeros(1, num_elements); % To check lower bound
inequality_holds_upper = zeros(1, num_elements); % To check upper bound
inequality_holds_both = zeros(1, num_elements);  % To check if both conditions hold

for i = 1:num_elements
    % Compute condition numbers for FIM and Gramian
    condition_FIM(i) = cond(all_FIM{i});
    condition_gramians(i) = cond(all_gramians{i});
    
    % Compute lower and upper bounds for the corollary
    lower_bound = max(1, condition_gramians(i));  % max(1, κ(W_o))
    upper_bound = condition_gramians(i);  % κ(W_o) itself
    
    % Check if the condition number of FIM lies between the bounds
    inequality_holds_lower(i) = lower_bound <= condition_FIM(i);
    inequality_holds_upper(i) = condition_FIM(i) <= upper_bound;
    inequality_holds_both(i) = inequality_holds_lower(i) && inequality_holds_upper(i);    % Both conditions
end

% Display results
disp('Results for Corollary Condition Check:');
for i = 1:num_elements
    disp(['For Matrix Index ', num2str(i)]);
    disp(['Condition of FIM: ', num2str(condition_FIM(i))]);
    disp(['Condition of Gramian: ', num2str(condition_gramians(i))]);
    disp(['Lower Bound: ', num2str(lower_bound)]);
    disp(['Upper Bound: ', num2str(upper_bound)]);
    
    if inequality_holds_both(i)
        disp('The inequality holds for BOTH the lower and upper bounds.');
    elseif inequality_holds_lower(i) && ~inequality_holds_upper(i)
        disp('The inequality holds for the LOWER bound only.');
    elseif ~inequality_holds_lower(i) && inequality_holds_upper(i)
        disp('The inequality holds for the UPPER bound only.');
    else
        disp('The inequality does NOT hold for this matrix.');
    end
    disp('-----------------------------------');
end

% Plot the condition numbers and bounds
figure;
semilogy(1:num_elements, condition_FIM, '-o', 'DisplayName', 'Condition Number of FIM');
hold on;
semilogy(1:num_elements, condition_gramians, '-x', 'DisplayName', 'Condition Number of Gramians');
title('Condition Numbers of FIM and Gramians');
xlabel('Element Index');
ylabel('Condition Number (Log Scale)');
legend;
hold off;


%%
% Given that R^-1 is a constant with eigenvalue 10^12
lambda_R_inv = 10^12;  % Eigenvalue of R^-1

% Initialize arrays to store eigenvalue checks
max_eigenvalue_FIM = zeros(1, num_elements);
min_eigenvalue_FIM = zeros(1, num_elements);
max_eigenvalue_gramians = zeros(1, num_elements);
min_eigenvalue_gramians = zeros(1, num_elements);

upper_bound_holds = zeros(1, num_elements);  % To check upper bound
lower_bound_holds = zeros(1, num_elements);  % To check lower bound

for i = 1:num_elements
    % Compute eigenvalues for FIM and Gramian
    eigen_FIM = eig(all_FIM{i});
    eigen_gramian = eig(all_gramians{i});
    
    % Extract maximum and minimum eigenvalues
    max_eigenvalue_FIM(i) = max(eigen_FIM);
    min_eigenvalue_FIM(i) = min(eigen_FIM);
    max_eigenvalue_gramians(i) = max(eigen_gramian);
    min_eigenvalue_gramians(i) = min(eigen_gramian);
    
    % Check if upper bound condition holds
    upper_bound_holds(i) = max_eigenvalue_FIM(i) <= lambda_R_inv * max_eigenvalue_gramians(i);
    
    % Check if lower bound condition holds
    lower_bound_holds(i) = min_eigenvalue_FIM(i) >= lambda_R_inv * min_eigenvalue_gramians(i);
end

% Display results
disp('Results for Eigenvalue Condition Check:');
for i = 1:num_elements
    disp(['For Matrix Index ', num2str(i)]);
    disp(['Max Eigenvalue of FIM: ', num2str(max_eigenvalue_FIM(i))]);
    disp(['Min Eigenvalue of FIM: ', num2str(min_eigenvalue_FIM(i))]);
    disp(['Max Eigenvalue of Gramian: ', num2str(max_eigenvalue_gramians(i))]);
    disp(['Min Eigenvalue of Gramian: ', num2str(min_eigenvalue_gramians(i))]);
    
    if upper_bound_holds(i)
        disp('Upper bound holds.');
    else
        disp('Upper bound does NOT hold.');
    end
    
    if lower_bound_holds(i)
        disp('Lower bound holds.');
    else
        disp('Lower bound does NOT hold.');
    end
    disp('-----------------------------------');
end

% Visualization using markers for upper and lower bound checks
figure;
hold on;

% Use different markers for bounds
for i = 1:num_elements
    if upper_bound_holds(i)
        plot(i, max_eigenvalue_FIM(i), 'go', 'DisplayName', 'Upper Bound Holds'); % Green circle if upper bound holds
    else
        plot(i, max_eigenvalue_FIM(i), 'rx', 'DisplayName', 'Upper Bound Fails'); % Red X if upper bound fails
    end
    
    if lower_bound_holds(i)
        plot(i, min_eigenvalue_FIM(i), 'bs', 'DisplayName', 'Lower Bound Holds'); % Blue square if lower bound holds
    else
        plot(i, min_eigenvalue_FIM(i), 'kx', 'DisplayName', 'Lower Bound Fails'); % Black X if lower bound fails
    end
end

title('Eigenvalue Condition Check for Upper and Lower Bounds');
xlabel('Matrix Index');
ylabel('Eigenvalues of FIM (Log Scale)');
legend({'Upper Bound Holds', 'Upper Bound Fails', 'Lower Bound Holds', 'Lower Bound Fails'});
hold off;

%%
% Initialize arrays to store maximum eigenvalues
max_eigenvalue_FIM = zeros(1, num_elements);
max_eigenvalue_gramians = zeros(1, num_elements);

for i = 1:num_elements
    % Compute eigenvalues for FIM and Gramian
    eigen_FIM = eig(all_FIM{i});
    eigen_gramian = eig(all_gramians{i});
    
    % Extract maximum eigenvalues
    max_eigenvalue_FIM(i) = max(eigen_FIM);
    max_eigenvalue_gramians(i) = max(eigen_gramian);
end

% Plot the maximum eigenvalues for FIM and Gramians
figure;
semilogy(1:num_elements, max_eigenvalue_FIM, '-o', 'DisplayName', 'Max Eigenvalue of FIM');
hold on;
semilogy(1:num_elements, max_eigenvalue_gramians, '-x', 'DisplayName', 'Max Eigenvalue of Gramian');
title('Maximum Eigenvalues of FIM and Gramians');
xlabel('Matrix Index');
ylabel('Maximum Eigenvalue (Log Scale)');
legend;
hold off;
%%

%%
% Given R^-1 = 10^12 for the single sensor
sigma_R_inv = 1e12;  % Scalar value for the maximum singular value of R^-1

% Assume you already have the Fisher Information Matrix (FIM) and Gramian
% Loop through each element if you have multiple time steps or matrices
for i = 1:num_elements
    % Approximate the derivative of Gramian (or use the Gramian directly)
    gramian_matrix = all_gramians{i};  % Gramian matrix at this time step
    
    % Fisher Information Matrix for the same index
    FIM_matrix = all_FIM{i};
    
    % Compute the weighted Gramian
    weighted_gramian = sigma_R_inv * gramian_matrix;  % Multiply by 10^12
    %weighted_gramian =  gramian_matrix;  % Multiply by 10^12
    
    % Check if the difference is positive semidefinite
    matrix_difference = weighted_gramian - FIM_matrix;

    
    % Eigenvalue check for positive semidefiniteness (all eigenvalues should be non-negative)
    eigenvalues = eig(matrix_difference);
    disp(eigenvalues);
    
    % Validate if all eigenvalues are non-negative
    if all(eigenvalues >= 0)
        disp(['Theorem holds for matrix index ', num2str(i)]);
    else
        disp(['Theorem does NOT hold for matrix index ', num2str(i)]);
    end
end

%%

%%
% Given R^-1 = 10^12 (scalar)
sigma_R_inv = 1e12;

% Loop through each element if you have multiple time steps or matrices
for i = 1:num_elements
    % Fisher Information Matrix for this index
    FIM_matrix = all_FIM{i};
    
    % Observability Gramian for the same index
    gramian_matrix = all_gramians{i};
    
    % Compute the eigenvalues of FIM and Gramian
    eigen_FIM = eig(FIM_matrix);
    eigen_gramian = eig(gramian_matrix);
    
    % Maximum and minimum eigenvalues of FIM and Gramian
    max_eigen_FIM = max(eigen_FIM);
    min_eigen_FIM = min(eigen_FIM);
    
    max_eigen_gramian = max(eigen_gramian);
    min_eigen_gramian = min(eigen_gramian);
    
    % Scale the Gramian eigenvalues by 10^12 (since R^-1 = 10^12)
    max_scaled_gramian = sigma_R_inv * max_eigen_gramian;
    min_scaled_gramian = sigma_R_inv * min_eigen_gramian;
    
    % Check Inequality (21)
    if max_eigen_FIM <= max_scaled_gramian
        disp(['Inequality (21) holds for matrix index ', num2str(i)]);
    else
        disp(['Inequality (21) does NOT hold for matrix index ', num2str(i)]);
    end
    
    % Check Inequality (22)
    if min_eigen_FIM >= min_scaled_gramian
        disp(['Inequality (22) holds for matrix index ', num2str(i)]);
    else
        disp(['Inequality (22) does NOT hold for matrix index ', num2str(i)]);
    end
end

%%
% Given R^-1 = 10^12 for the single sensor
sigma_R_inv = 1e12;  % Scalar value for the maximum singular value of R^-1

% Initialize arrays for storing eigenvalue spectra
eigenvalue_spectrum_FIM = cell(1, num_elements);
eigenvalue_spectrum_Gramian = cell(1, num_elements);

% Loop through each matrix
for i = 1:num_elements
    % Fisher Information Matrix for this index
    FIM_matrix = all_FIM{i};
    
    % Observability Gramian for this index
    gramian_matrix = all_gramians{i};
    
    % Compute the eigenvalues of FIM and Gramian
    eigen_FIM = eig(FIM_matrix);
    eigen_gramian = eig(gramian_matrix) * sigma_R_inv;
    
    % Sort the eigenvalues in ascending order for better visualization
    eigenvalue_spectrum_FIM{i} = sort(eigen_FIM, 'ascend');
    eigenvalue_spectrum_Gramian{i} = sort(eigen_gramian, 'ascend');
end

% Plot the sorted eigenvalue spectrum comparison for each matrix index
figure;
hold on;
for i = 1:num_elements
    plot(eigenvalue_spectrum_FIM{i}, '-o', 'DisplayName', ['FIM Matrix ' num2str(i)]);
    plot(eigenvalue_spectrum_Gramian{i}, '--x', 'DisplayName', ['Gramian Matrix ' num2str(i)]);
end
hold off;
title('Eigenvalue Spectrum Comparison (Log Scale)');
xlabel('Eigenvalue Index');
ylabel('Eigenvalue (Log Scale)');
set(gca, 'YScale', 'log');  % Set y-axis to log scale
legend('show');


%%
% Initialize arrays for storing eigenvalue ratios
eigenvalue_ratios = cell(1, num_elements);

% Loop through each matrix index
for i = 1:num_elements
    % Fisher Information Matrix for this index
    FIM_matrix = all_FIM{i};
    
    % Observability Gramian for this index
    gramian_matrix = all_gramians{i};
    
    % Compute the eigenvalues of FIM and Gramian
    eigen_FIM = eig(FIM_matrix);
    eigen_gramian = eig(gramian_matrix) * sigma_R_inv;
    
    % Compute the ratio of corresponding eigenvalues
    eigenvalue_ratios{i} = eigen_FIM ./ eigen_gramian;
end

% Plot the eigenvalue ratio comparison for each matrix index
figure;
hold on;
for i = 1:num_elements
    plot(eigenvalue_ratios{i}, '-o', 'DisplayName', ['Eigenvalue Ratio Matrix ' num2str(i)]);
end
hold off;
title('Eigenvalue Ratios (FIM / Gramian)');
xlabel('Eigenvalue Index');
ylabel('Ratio');
set(gca, 'YScale', 'log');  % Set y-axis to log scale
legend('show');

%%
% Determine the maximum number of eigenvalues across all matrices
max_eigenvalue_size = 0;  % Initialize max size to 0

% First loop to find the largest eigenvalue set
for i = 1:num_elements
    FIM_matrix = all_FIM{i};  % Get FIM matrix for the index
    num_eigenvalues = length(eig(FIM_matrix));  % Get number of eigenvalues
    if num_eigenvalues > max_eigenvalue_size
        max_eigenvalue_size = num_eigenvalues;  % Update the max size
    end
end

% Initialize matrix to store eigenvalue differences
eigenvalue_differences = zeros(num_elements, max_eigenvalue_size);  % Zero-pad for uniform size

% Loop through each matrix index to calculate eigenvalue differences
for i = 1:num_elements
    % Fisher Information Matrix for this index
    FIM_matrix = all_FIM{i};
    
    % Observability Gramian for this index
    gramian_matrix = all_gramians{i};
    
    % Compute the eigenvalues of FIM and Gramian
    eigen_FIM = eig(FIM_matrix);
    eigen_gramian = eig(gramian_matrix) * sigma_R_inv;
    
    % Compute the absolute difference between eigenvalues
    eigen_diff = abs(eigen_FIM - eigen_gramian);
    
    % Store the difference in the matrix (pad with zeros for shorter eigenvalue sets)
    eigenvalue_differences(i, 1:length(eigen_diff)) = eigen_diff;
end

% Plot the heatmap of eigenvalue differences
figure;
imagesc(log10(eigenvalue_differences));  % Log scale for better contrast
colorbar;
title('Heatmap of Eigenvalue Differences (Log Scale) between FIM and gramains');
xlabel('Eigenvalue Index');
ylabel('Positions taken by moving robot');


%%

%%

%%


%function to plot points

%%
function plotLocations(locations,source)
    % Create a new figure
    figure;
    
    % Plot each location as a small circle
    scatter(locations(:,1), locations(:,2), 10, 'MarkerEdgeColor', 'b', 'MarkerFaceColor', 'b', 'Marker', 'o');
    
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
    title('Trajectory using FIM');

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
    distance_to_source = norm(center-source);
    
    if distance_to_source >= 50
        radius = 50;
    else 
        radius = 50 * (1/conc);
    end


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
end



    % Clip the points to the grid size, ensuring they stay within the 300x300 grid
    %points = min(max(points, 0), 300);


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


function obs_gramian = estimate_obs_grams(D_theta,comp_P,sigma_e,mu,CRB_theta,rt_next)
    CRB_theta = estimate_CRB_theta(D_theta, comp_P, sigma_e, mu);
    CRB_bounds = [CRB_theta(1,1) , CRB_theta(2,2)]
    CRB = [CRB; CRB_bounds];

    %find FIM trace and append to the matrix 
    %compute the FIM by inverting the CRB matrix
    FIM_theta = inv(CRB_theta);
    %disp("FIM matrix");
    %disp(FIM_theta)
    
    %compute trace of the FIM
    FIM_trace = trace(FIM_theta);
    FIM_TR = [FIM_TR;FIM_trace];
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
    theta = optimvar('theta', 2, 'LowerBound', [-250, -250], 'UpperBound', [250, 250]);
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

     % Debugging atan2: Optionally compute atan2 for comparison
    debug_angle = atan2(rt_k(end, 2) - theta_hat(2), rt_k(end, 1) - theta_hat(1));
    %disp(['Debug atan2 angle in estimation: ', num2str(debug_angle)]);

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
    

        %just distance and the code below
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
%sensor model with fixed single source
function concentration = getConcentration(x, y, t,source)
    mu = 1; % Strength of the source (kg/sec)
    k = 25; % Diffusivity (m^2/sec)
    %rho = [-50, -50]; % Source location
    rho = source;
    r = [x, y]; % Sensor location
    %r_minus_rho = r - rho;
    distance = norm(r - rho);
    %disp(['Distance from sensor to source: ', num2str(distance)]);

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




% Function to get perturbed sensor readings at a single time step
function [sensor_plus_x, sensor_minus_x, sensor_plus_y, sensor_minus_y] = get_perturbed_readings(x,y,epsilon,time,mu,b,sigma_e,theta_hat,k,t0)
    % Positive and negative perturbations along x and y axes

    X_temp_temp = [mu;b];

    % K = length(A_temporary);  % Number of rows in A_temporary
    % final_matrix = 0;  % Initialize the final 2x2 matrix
    % 
    % for i = 1:K
    %     % Get the i-th row of A_temporary
    %     A_row = A_temporary(i, :);
    % 
    %     % Multiply the row (1x2) by X_temp (2x1), result is a 2x1 matrix
    %     result = A_row * X_temp_temp;
    % 
    %     % Add the noise (constant randn() * sigma_e)
    %     result = result + (randn() * sigma_e);
    % 
    % 
    % 
    %     % Accumulate to the final matrix
    %     final_matrix = final_matrix + result;
    % end
    % 
    % % Display the final matrix
    % disp("Final Matrix shape");
    % disp(final_matrix);
    % disp(size(final_matrix));



    plus_x_point = [x+epsilon,y];
    a_plus_x = estimate_a(time,plus_x_point,theta_hat,k,t0);
    a_plus_x = round(a_plus_x,15);
    %A_plus_x = [A_temporary;a_plus_x]; %append at last
    sensor_plus_x = (a_plus_x * X_temp_temp) + (sigma_e *randn());
   % sensor_plus_x = sum(sensor_plus_x);
    


    minus_x_point = [x-epsilon,y];
    a_minus_x = estimate_a(time,minus_x_point,theta_hat,k,t0);
    a_minus_x = round(a_minus_x,15);
    %A_minus_x = [A_temporary;a_minus_x]; %append at last
    sensor_minus_x = (a_minus_x * X_temp_temp) + (sigma_e *randn());
    %sensor_minus_x = (a_minus_x * X_temp_temp)
    %sensor_minus_x = sum(sensor_minus_x);

    plus_y_point = [x,y+epsilon];
    a_plus_y = estimate_a(time,plus_y_point,theta_hat,k,t0);
    a_plus_y = round(a_plus_y,15);
    %A_plus_y = [A_temporary;a_plus_y]; %append at last
    sensor_plus_y = (a_plus_y * X_temp_temp) + (sigma_e *randn());
    %sensor_plus_y = (a_plus_y * X_temp_temp)
    %sensor_plus_y = sum(sensor_plus_y);

    minus_y_point = [x,y-epsilon];
    a_minus_y = estimate_a(time,minus_y_point,theta_hat,k,t0);
    a_minus_y = round(a_minus_y,15);
    %A_minus_y = [A_temporary;a_minus_y]; %append at last
    sensor_minus_y = (a_minus_y * X_temp_temp) + (sigma_e *randn());
    %sensor_minus_y = (a_minus_y * X_temp_temp);
    %sensor_minus_y = sum(sensor_minus_y); 


end

% Function to calculate the empirical observability Gramian for a single time step
function gramian = calculate_single_step_gramian(phi_epsilon, epsilon)
    % Calculate Gramian using Phi_epsilon
    gramian = (1 / (4 * epsilon^2)) * (phi_epsilon * phi_epsilon');
    %gramian = (phi_epsilon * phi_epsilon');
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