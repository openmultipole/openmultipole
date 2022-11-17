def comb(items, n):
    if n==0: yield []
    else:
        for i in xrange(len(items)):
            for cc in comb(items[:i]+items[i+1:],n-1):
                yield [items[i]]+cc

def ucomb(items, n):
    if n==0: yield []
    else:
        for i in xrange(len(items)):
            for cc in ucomb(items[i+1:],n-1):
                yield [items[i]]+cc
            
def sel(items, n):
    if n==0: yield []
    else:
        for i in xrange(len(items)):
            for ss in sel(items, n-1):
                yield [items[i]]+ss

def perm(items):
    return comb(items, len(items))

def unpack(data, MAP):
  pass
