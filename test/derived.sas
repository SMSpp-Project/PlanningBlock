begin_version
3
end_version
begin_metric
1
end_metric
5
begin_variable
pos
-1
3
Atom at(p0)
Atom at(p1)
Atom at(p2)
end_variable
begin_variable
open
0
2
NegatedAtom open()
Atom open()
end_variable
begin_variable
key
-1
2
NegatedAtom holding(key)
Atom holding(key)
end_variable
begin_variable
ok
0
2
Atom ok()
NegatedAtom ok()
end_variable
begin_variable
closed
1
2
NegatedAtom closed()
Atom closed()
end_variable
0
begin_state
0
0
0
1
0
end_state
begin_goal
2
0 2
3 0
end_goal
6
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
pass p1 p2
1
1 1
1
0 0 1 2
1
end_operator
begin_operator
sneak p1 p2
1
4 1
1
0 0 1 2
1
end_operator
begin_operator
take-key p0
1
0 0
1
0 2 0 1
2
end_operator
begin_operator
take-key p2
1
0 2
1
0 2 0 1
1
end_operator
3
begin_rule
1
2 1
1 0 1
end_rule
begin_rule
1
1 1
3 1 0
end_rule
begin_rule
1
1 0
4 0 1
end_rule
