clear;

% Define The necessary components first:

% Connection Matrix:
% Define the joints (rows) and the members (columns) connecting the joints
% together. If row 0 and row 1 are both 1s in col 0, then it means "Joint 1
% and 0 are connected through member 0"

C = [
%M1 M2 M3 M4 M5 M6 M7 M8 M9 M10 M11 M12 M13
 1  1  0  0  0  0  0  0  0  0   0   0   0; % 1
 1  0  1  1  0  0  0  0  0  0   0   0   0; % 2
 0  1  1  0  1  1  0  0  0  0   0   0   0; % 3
 0  0  0  0  1  0  1  1  0  0   0   0   0; % 4
 0  0  0  1  0  1  1  0  1  1   0   0   0; % 5
 0  0  0  0  0  0  0  0  1  0   1   1   0; % 6
 0  0  0  0  0  0  0  1  0  1   1   0   1; % 7
 0  0  0  0  0  0  0  0  0  0   0   1   1  % 8
];


% Support Matrices:
% Each row defines a joint. Each column defines the unknown reaction forces. Define where there is a Horizontal force in Sx
% and a Vertical force in Sy.

J = 8;

Sx = zeros(J,3);
Sy = zeros(J,3);

Sx(1,1) = 1;   % pin x
Sy(1,2) = 1;   % pin y
Sy(8,3) = 1;   % roller

% X and Y describe physical locations of the joints. 
X = [0 6 6 12 12 18 18 26];
Y = [0 0 6 12 0 0 6 0];

% Vector L represents a column vector of the external forces. It must be
% twice as long as the # of joints, to account for the first half (X) and
% the second half (Y) of the load.

L = zeros(2*J,1);
L(J+5) = -32; %32 oz downward


% Save to a .mat file
save('TrussDesign.mat', 'C', 'Sx', 'Sy', 'X', 'Y', 'L');
% Load data from the input file
load('TrussDesign.mat');

% Initialize matrices and variables
j = size(C, 1);        
m = size(C, 2);        
length = get_length(X, Y, C);
A = find_A(C, X, Y, L, Sx, Sy);
T = -A\L; 

[row_mem, col_mem] = size(C);
p_crit = 37.5 * (10 ./ length).^2;


R = T(1:end-3) ./ max(abs(L)); % Take the magnitude of L (Otherwise R will be dividing by 0)


failure_loads = -p_crit./R';
failure_loads(failure_loads < 0) = inf;
maxload = min(abs(failure_loads));


% Determine critical member (will be the one that buckles first)
critMember = find(abs(failure_loads) == maxload);

    


% Calculate total cost of Truss:

total_length = sum(length);
num_joint = size(C, 1);
total_cost = (10 * num_joint) + (1 * total_length);



% Display results:
fprintf('%%EK301 Section A2: Eric, Gabe, Jackson:\n');
fprintf('Load: %.2f oz.\n', sum(abs(L))); % Make magnitude of L...
fprintf('Member forces in oz:\n');
for i = 1:m
    state = 'T';
    if T(i) < 0, state = 'C'; end
    fprintf('m%d: %.3f (%s)\n', i, abs(T(i)), state);
end
fprintf('Critical Member is: m%d\n', critMember)


fprintf('Reaction forces in oz:\n');
fprintf('Sx1: %.2f\n', T(end-2));
fprintf('Sy1: %.2f\n', T(end-1));
fprintf('Sy2: %.2f\n', T(end));



load_cost_ratio = maxload / total_cost;
fprintf('Cost of truss: $%.2f\n', total_cost);
fprintf('Theoretical max load/cost ratio is oz/$: %.4f\n', load_cost_ratio);
fprintf('The max load is: %.4f\n', maxload);

fprintf('The member lengths are: \n');
get_length_print(X,Y,C);




function A = find_A(C, X, Y, L, Sx, Sy)

    col_num = size(C, 2) + 3;
    row_num = size(L, 1);
    A = zeros([row_num col_num]); % Create a Matrix of 0s to fill in later. 


    joint_loc = get_joints(C); 
    [num_rows, num_cols] = size(joint_loc);

  
    for col = 1:num_cols
        length = get_length(X, Y, C);
        A(joint_loc(1, col), col) = ( X(joint_loc(2,col)) - X(joint_loc(1,col)) )/length(col); 
        A(joint_loc(2, col), col) = ( X(joint_loc(1,col)) - X(joint_loc(2,col)) )/length(col); 
        A((joint_loc(1, col) + (row_num/2)), col) = (Y(joint_loc(2,col)) - Y(joint_loc(1,col)))/length(col); 
        A((joint_loc(2, col) +(row_num/2)), col) = (Y(joint_loc(1,col)) - Y(joint_loc(2,col)))/length(col); 
    end

    vec1 = Sx(:,1);
    vec2 = Sy(:,2)';
    vec3 = Sy(:,3)';
    
    A(find(vec1 == 1),end-2) = Sx(find(vec1 == 1));
    A((find(vec2 == 1) + row_num/2),end-1) = Sy(find(vec2 == 1),end-1);
    A((find(vec3 == 1) + row_num/2),end) = Sy(find(vec3 == 1),end);
end


% Determine length of each member:
function length = get_length(X, Y, C)
    length = zeros(1, size(C, 2));
    for col = 1:size(C, 2)
        % Find which joints are connected by this member
        joint_indices = find(C(:, col) == 1);
        
        if numel(joint_indices) == 2
            x1 = X(joint_indices(1));
            y1 = Y(joint_indices(1));
            x2 = X(joint_indices(2));
            y2 = Y(joint_indices(2));
            length(col) = sqrt((x2 - x1)^2 + (y2 - y1)^2);
        end
    end
end

function length = get_length_print(X, Y, C)
    length = zeros(1, size(C, 2));
    for col = 1:size(C, 2)
        % Find which joints are connected by this member
        joint_indices = find(C(:, col) == 1);
        
        if numel(joint_indices) == 2
            x1 = X(joint_indices(1));
            y1 = Y(joint_indices(1));
            x2 = X(joint_indices(2));
            y2 = Y(joint_indices(2));
            length(col) = sqrt((x2 - x1)^2 + (y2 - y1)^2);
            % Print the length for the current member
            fprintf('m%d: %.3f inches\n', col, length(col));
        end
    end
end




function joint_index = get_joints(C)
    num_cols = size(C, 2);
    for col = 1:num_cols
        current_column = C(:, col);
        joint_loc = find(current_column == 1);
        joint_index(:,col) = joint_loc;
    end
end

fprintf('Buckling strengths for compression members:\n');
for i = 1:m
    if T(i) < 0
        fprintf('m%d: %.3f oz (+/- 10 oz)\n', i, p_crit(i));
    end
end

fprintf('Member forces at max load:\n');
scale = maxload / max(abs(L));
for i = 1:m
    state = 'T';
    if T(i) < 0, state = 'C'; end
    fprintf('m%d: %.3f (%s)\n', i, abs(T(i))*scale, state);
end

 
% Output format The output from your code should display your group member names and
% course section identifier, along with the applied load, truss cost, and load/cost ratio for the truss.
% Your code should print out the identifier for each member, and the magnitude of the member’s
% load with a (T) if in tension or a (C) if the member is in compression. It should also list the
% label for the reaction force, followed by its value. For example, if the load you apply is 30 oz.,
% and the members have been designated as m1, m2, ... m15, the output should appear as:
% \% EK301, Section A1, Group 1: Washington R., Emily R., 2/15/20xx.
% Load: 30 oz
% Member forces in oz
% m1: 0.991 (C)
% m2: 0.273 (T)
% . . .
% m15: 0.827 (T)
% Reaction forces in oz:
% Sx1: 0.0
% Sy1: 0.75
% Sy2: 0.25
% Cost of truss: $319
% Theoretical max load/cost ratio in oz/$: 0.0031


% Yurt