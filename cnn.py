from train import *
class CNN(nn.Module):
    def __init__(self,word):
        super().__init__()
        self.word=word
        if word:self.embed=nn.Embedding(4096,16)
        self.layers=nn.Sequential(nn.Conv1d(16 if word else 4,32,7),nn.ReLU(),nn.AdaptiveAvgPool1d(1),nn.Flatten(),nn.Linear(32,1))
    def forward(self,q):
        v=self.embed(q) if self.word else fn.one_hot(q,4).float()
        return self.layers(v.transpose(1,2)).flatten()
if __name__=='__main__':
 for word in [False,True]:
    data=torch.tensor(np.load(cache/'base.npz')['tokens' if word else 'bases'],dtype=torch.long)
    for seed in seeds:
        torch.manual_seed(seed)
        m=CNN(word)
        opt=torch.optim.AdamW(m.parameters(),lr=.004)
        key=('embedding' if word else 'onehot')+'_CNN_'+str(seed)
        elapsed=0.
        for epoch in range(1,9):
            t=time0();m.train();losses=[]
            for idx in torch.randperm(N).split(256):
                opt.zero_grad();loss=fn.binary_cross_entropy_with_logits(m(data[idx]),y[idx])
                loss.backward();opt.step();losses.append(loss.item())
            elapsed+=time0()-t
            m.eval()
            with torch.no_grad():log(key,epoch,np.mean(losses),roc_auc_score(Y[val],m(data[val]).numpy()))
        with torch.no_grad():
            logits=torch.cat([m(q) for q in data.split(256)]).numpy()
            q=data[test];times=[]
            for _ in range(3):
                t=time0();torch.cat([m(b) for b in q.split(256)]);times.append(time0()-t)
        save(key,logits,m.state_dict(),elapsed,np.median(times),256)
        print(key,elapsed,flush=True)

