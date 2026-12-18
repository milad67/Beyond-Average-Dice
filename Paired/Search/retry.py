from retrieve import *
code=Path('retrieve.py').read_text().split("if __name__=='__main__':")[1]
queries={k:(r,{**a,'resultType':'lite','pageSize':200}) for k,(r,a) in queries.items() if k.startswith('EP')}
exec('if True:'+code)
