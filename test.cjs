const fs=require('fs'),vm=require('vm'),path=require('path');
const code=fs.readFileSync(path.join(__dirname,'JetLab.html'),'utf8').split('</script><script>').pop().split('</script>')[0];
const els={};const context={document:{getElementById:id=>els[id]??={on(){}}},Plotly:{react(id,tr){els[id]??={on(){}};els[id].tr=tr}},atob,console,clearTimeout,setTimeout};
vm.runInNewContext(code+fs.readFileSync(__filename,'utf8').split('/*CHECKS').pop().split('*/')[0],context)
/*CHECKS
for(let k of [45,90,135]){
 for(let [n,r] of data[k].rows.entries()){
 select(k,r.gpm);
 if($('curve').tr.length!==2||$('curve').tr[1].name!=='Selected'||$('kind').textContent!=='Surrogate prediction')throw Error('training cases visible');
 if(Math.abs(r.force_N-current.F)>1e-8||!$('water').tr[0].i.length||current.P.length!==data[key].tri.length)throw Error('anchor');
 }

 select(k,5);console.log(k,current.F,$('water').tr[0].i.length,Math.max(...current.P))
}
let caught=false;try{model('135',9,false)}catch(e){caught=true}if(!caught)throw Error('range');
*/
