import os,sys
from pathlib import Path
if Path('cuda_chunk').exists():sys.path.insert(0,str(Path('cuda_chunk').resolve()))
import torch,hashlib,gzip,numpy as np,csv,time,gc
from transformers import BertModel,EsmModel
torch.set_num_threads(3)
assert torch.cuda.is_available()
print(torch.__version__,torch.cuda.get_device_name(),flush=True)
seq=gzip.open('windows.txt.gz','rt').read().splitlines()
rows=list(csv.DictReader(open('cohort.csv')))
n=10000
y=torch.tensor([float(r['y']) for r in rows[:n]],device='cuda')
for path,tag,cls in [('DNA_bert_6','DNA',BertModel),('nucleotide-transformer-500m-human-ref','NT',EsmModel)]:
 if len(sys.argv)>1 and tag!=sys.argv[1]:continue
 p=Path(path)
 with (p/'pytorch_model.bin').open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==(p/'hash.txt').read_text().strip()
 torch.manual_seed(42)
 vocab={w:i for i,w in enumerate((p/'vocab.txt').read_text().splitlines())}
 def encode(s):
    if tag=='DNA':return [vocab['[CLS]']]+[vocab[s[i:i+6]] for i in range(195)]+[vocab['[SEP]']]
    return [vocab['<cls>']]+[vocab[s[i:i+6]] for i in range(0,198,6)]+[vocab[b] for b in s[198:]]
 tokens=torch.tensor([encode(s) for s in seq],device='cuda')
 model,info=cls.from_pretrained(path,local_files_only=True,weights_only=True,add_pooling_layer=False,dtype=torch.float16,output_loading_info=True)
 print(tag,info['missing_keys'],info['unexpected_keys'][:15],flush=True)
 assert not info['missing_keys'] and not info['mismatched_keys']
 model.to('cuda');model.eval();model.requires_grad_(False)
 def pool(q):
    z=model(input_ids=q).last_hidden_state
    return z[:,1:-1 if tag=='DNA' else None].float().mean(1)
 torch.cuda.reset_peak_memory_stats()
 with torch.no_grad():
    pool(tokens[:8]);torch.cuda.synchronize();start=time.perf_counter()
    parts=[]
    for i,b in enumerate(tokens.split(64)):
        parts.append(pool(b).cpu())
        if i%100==0:print(tag,i,time.perf_counter()-start,flush=True)
    features=torch.cat(parts).numpy();assert np.isfinite(features).all()
    np.save('cache/'+tag+'.npy',features)
    print(tag,'frozen',time.perf_counter()-start,torch.cuda.max_memory_allocated(),flush=True)
 # Partial fine tuning, one fixed epoch. No untrusted remote model code.
 last=model.encoder.layer[-1];last.float().requires_grad_(True)
 head=torch.nn.Linear(model.config.hidden_size,1).cuda()
 optimizer=torch.optim.AdamW([{'params':last.parameters(),'lr':1.e-5},{'params':head.parameters(),'lr':.001}])
 scale=torch.amp.GradScaler('cuda')
 start=time.perf_counter()
 last.train()
 with open(tag+'_loss.csv','w') as h:
    print('step,loss',file=h)
    for i,b in enumerate(torch.randperm(n,device='cuda').split(32)):
        optimizer.zero_grad()
        with torch.autocast('cuda',dtype=torch.float16):
            z=head(pool(tokens[b])).flatten()
            loss=torch.nn.functional.binary_cross_entropy_with_logits(z,y[b])
        assert torch.isfinite(loss)
        scale.scale(loss).backward();scale.step(optimizer);scale.update()
        print(i,loss.item(),sep=',',file=h)
 model.eval();print(tag,'fit',time.perf_counter()-start,flush=True)
 torch.save({'last':last.state_dict(),'head':head.state_dict()},tag+'_tuned.pt')
 start=time.perf_counter()
 with torch.no_grad(),torch.autocast('cuda',dtype=torch.float16):
    logits=torch.cat([head(pool(q)).flatten().float().cpu() for q in tokens.split(64)]).numpy()
    assert np.isfinite(logits).all()
    np.save('cache/'+tag+'_tuned.npy',logits)
    print(tag,'test all',time.perf_counter()-start,torch.cuda.max_memory_allocated(),flush=True)
 del model,last,optimizer,head,parts
 gc.collect();torch.cuda.empty_cache()


