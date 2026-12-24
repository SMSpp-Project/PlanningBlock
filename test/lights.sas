begin_version
3
end_version
begin_metric
1
end_metric
4
begin_variable
pos
-1
3
Atom at(p0)
Atom at(p1)
Atom at(p2)
end_variable
begin_variable
lamp0
-1
2
Atom off(l0)
Atom on(l0)
end_variable
begin_variable
lamp1
-1
2
Atom off(l1)
Atom on(l1)
end_variable
begin_variable
lamp2
-1
2
Atom off(l2)
Atom on(l2)
end_variable
0
begin_state
1
0
0
0
end_state
begin_goal
2
1 1
3 1
end_goal
5
begin_operator
move p0 p1
0
1
0 0 0 1
1
end_operator
begin_operator
move p1 p0
0
1
0 0 1 0
1
end_operator
begin_operator
move p1 p2
0
1
0 0 1 2
1
end_operator
begin_operator
move p2 p1
0
1
0 0 2 1
1
end_operator
begin_operator
press
0
3
1 0 0 1 -1 1
1 0 1 2 -1 1
1 0 2 3 -1 1
2
end_operator
0
