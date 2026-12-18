from retrieve import *
code=Path('retrieve.py').read_text().split("if __name__=='__main__':")[1]
args={'filter':'from_publication_date:2018-01-01,to_publication_date:2026-12-18,title.search:(brain OR glioma OR BraTS OR glioblastoma) AND segmentation AND ("sequence dropout" OR "missingness" OR "modality-incomplete" OR "partial modalities" OR "modality-robust" OR "modality-independent" OR "arbitrary modalities" OR "arbitrary subset" OR "sequence dropout" OR "incomplete sequences" OR "absent modalities" OR "self-support" OR "modality imputation" OR "limited modalities" OR "modality-agnostic" OR "varying modalities")','per_page':200,'select':queries['OA1'][1]['select']}
queries={'OA3':(oa,args),**{k:(r,{**a,'resultType':'lite','pageSize':1000}) for k,(r,a) in queries.items() if k.startswith('EP')}}
exec('if True:'+code)
