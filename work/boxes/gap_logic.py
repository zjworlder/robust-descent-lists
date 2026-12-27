"""Independent finite endpoint test of the adjacent-gap recursion. Standard library only.
There are 15 interval types on 3 ordered knots including all open/closed endpoint variants.
Each intervening component has its own representative.
"""
from itertools import product,combinations
grid=tuple(range(5))
intervals=tuple((a,b) for a in grid for b in grid if a<=b)
# Knot positions 0,2,4. Positions 1,3 stand for the two entire open components.
def count_gap(rows,edges):
    S={x for x in grid if all(x<=h for _,h in rows)}
    for k in range(1,6):
        if any(all(x>=l for l,_ in rows) for x in S):return k
        S={b for b in grid if any(a<=b and not any(a<rows[i][0] and rows[j][1]<b for i,j in edges)for a in S)}
    return None
def count_enum(rows,sets):
    for k in range(1,6):
        for points in combinations(grid,k):
            if all(any(all(rows[i][0]<=x<=rows[i][1]for i in group)for x in points)for group in sets):return k
    return None
def run():
    count=0;freq={}
    for sensors in [(0,1,2),(0,1,4)]:
        for radius in (0,1,2):
            reports={s+q for s in sensors for q in [-radius,radius]}
            sets={tuple(i for i,h in enumerate(sensors)if abs(h-y)<=radius)for y in reports}
            edges=[(i,j)for i,j in product(range(3),repeat=2)if abs(sensors[i]-sensors[j])<=2*radius]
            for rows in product(intervals,repeat=3):
                got=count_gap(rows,edges);ref=count_enum(rows,sets)
                if got!=ref:raise ValueError((rows,sensors,radius,got,ref))
                count+=1;freq[str(got)]=freq.get(str(got),0)+1
    print('Finite logical cross-check',count,'families',freq)
if __name__=='__main__':run()
