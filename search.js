
(function(){var box=document.getElementById("q"),hits=document.getElementById("hits"),toc=document.getElementById("toc"),idx=null,base=box.dataset.base;
function load(cb){if(idx)return cb();fetch(base+"search.json").then(function(r){return r.json()}).then(function(j){idx=j;cb()})}
box.addEventListener("input",function(){var q=box.value.trim().toLowerCase();if(q.length<3){hits.innerHTML="";toc.style.display="";return}
load(function(){var out=[];idx.forEach(function(p){var i=p.t.toLowerCase().indexOf(q);if(i>=0){var s=p.t.substring(Math.max(0,i-50),i+70);out.push("<a href=\""+base+p.u+"\">"+p.h+"<span class=ctx>&hellip;"+s.replace(/</g,"&lt;")+"&hellip;</span></a>")}});
hits.innerHTML=out.length?out.slice(0,40).join(""):"<i>nothing found</i>";toc.style.display="none"})})})();
