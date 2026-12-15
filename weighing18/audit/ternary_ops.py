"""Exact ternary row reduction, signed span and integer dot product."""
def rref(M):
    a=[[x%3 for x in row] for row in M]
    n=len(a[0]);p=[]
    for j in range(n):
        r=len(p)
        i=next((i for i in range(r,len(a))if a[i][j]),None)
        if i is None:continue
        a[r],a[i]=a[i],a[r]
        x=[t*a[r][j]%3 for t in a[r]];a[r]=x
        for i in range(len(a)):
            if i!=r and a[i][j]:a[i]=[(t-a[i][j]*y)%3 for t,y in zip(a[i],x)]
        p.append(j)
    return tuple(tuple(x)for x in a[:len(p)])
def span(B):
    v=[(0,)*len(B[0])]
    for y in B:v.extend([tuple((a+s*b+1)%3-1 for a,b in zip(x,y))for x in v for s in [1,-1]])
    return v
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
