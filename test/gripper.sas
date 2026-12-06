begin_version
3
end_version
begin_metric
0
end_metric
4
begin_variable
robot
-1
2
Atom at-robby(rooma)
Atom at-robby(roomb)
end_variable
begin_variable
ball1
-1
3
Atom at(ball1, rooma)
Atom at(ball1, roomb)
Atom carry(ball1)
end_variable
begin_variable
ball2
-1
3
Atom at(ball2, rooma)
Atom at(ball2, roomb)
Atom carry(ball2)
end_variable
begin_variable
hand
-1
2
Atom free
Atom busy
end_variable
1
begin_mutex_group
2
3 0
3 1
end_mutex_group
begin_state
0
0
0
0
end_state
begin_goal
2
1 1
2 1
end_goal
10
begin_operator
move rooma roomb
0
1
0 0 0 1
1
end_operator
begin_operator
move roomb rooma
0
1
0 0 1 0
1
end_operator
begin_operator
pick ball1 rooma
1
0 0
2
0 1 0 2
0 3 0 1
1
end_operator
begin_operator
pick ball1 roomb
1
0 1
2
0 1 1 2
0 3 0 1
1
end_operator
begin_operator
pick ball2 rooma
1
0 0
2
0 2 0 2
0 3 0 1
1
end_operator
begin_operator
pick ball2 roomb
1
0 1
2
0 2 1 2
0 3 0 1
1
end_operator
begin_operator
drop ball1 rooma
1
0 0
2
0 1 2 0
0 3 1 0
1
end_operator
begin_operator
drop ball1 roomb
1
0 1
2
0 1 2 1
0 3 1 0
1
end_operator
begin_operator
drop ball2 rooma
1
0 0
2
0 2 2 0
0 3 1 0
1
end_operator
begin_operator
drop ball2 roomb
1
0 1
2
0 2 2 1
0 3 1 0
1
end_operator
0
