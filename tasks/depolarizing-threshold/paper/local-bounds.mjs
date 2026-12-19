import {readFileSync as get,writeFileSync as put} from "node:fs"
import {marked} from "marked"
import {chromium} from "playwright"
import {resolve,dirname} from "node:path"
import {pathToFileURL,fileURLToPath} from "node:url"
import katex from 'katex'
import {mkdirSync} from 'node:fs'
const root=dirname(fileURLToPath(import.meta.url))
const target=resolve(process.argv[2]||'build')
mkdirSync(target,{recursive:true})
const source=get(resolve(root,'../audit/update-20261219/proof-ru.md'),'utf8')
const math=[]
const filtered=source.replace(/\$\$([\s\S]*?)\$\$|\$([^\n$]*?)\$/g,(_,a,b)=>{
 const block=a!==undefined
 const eq=katex.renderToString((a??b).trim(),{displayMode:block,throwOnError:true,strict:'error',trust:false})
 math.push(eq)
 return 'EQUATIONBEG'+(math.length-1)+'EQEND'
})
const base=resolve(dirname(fileURLToPath(import.meta.resolve('katex'))),'..')+'/'
const css=get(base+'dist/katex.min.css','utf8').replace(/url\((fonts\/[^)]+\.woff2)\) format\("woff2"\),url\([^)]+\) format\("woff"\),url\([^)]+\) format\("truetype"\)/g,(_,p)=>'url(data:font/woff2;base64,'+get(base+'dist/'+p).toString('base64')+') format("woff2")')
if(css.includes('url(fonts'))throw Error('Missing local fonts')
let body=marked.parse(filtered).replace(/EQUATIONBEG(\d+)EQEND/g,(_,i)=>math[+i])
  .replace(/<table>/g,'<div class="scroll"><table>').replace(/<\/table>/g,'</table></div>')
  .replace(/<h2>(\d)\. ([^<]+)<\/h2>/g,'<h2 id="s$1"><a href="#s$1">$1.</a> $2</h2>')
const top='<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>C11 · Оценки для пяти и шести применений</title><!--'+get(base+'LICENSE','utf8')+'--><style>'+css+get(resolve(root,'local-bounds.css'),'utf8')+'</style><body><main><nav><b>C11</b><a href="#s2">Граница</a><a href="#s4">5 кубитов</a><a href="#s5">6 кубитов</a><a href="#s9">Проверка</a></nav>'
const out=resolve(target,'note.html')
put(out,top+body+'</main></body></html>')
const browser=await chromium.launch({channel:'chrome',headless:true})
try {
  for(const width of [1110,390]) {
    const page=await browser.newPage({viewport:{width,height:870}})
    const errors=[]
    page.on('pageerror',msg=>errors.push(String(msg)))
    page.on('requestfailed',q=>errors.push(q.url().slice(0,40)))
    await page.goto(pathToFileURL(out).href)
    await page.evaluate(()=>document.fonts.ready)
    const result=await page.evaluate(()=>({
      equations:document.querySelectorAll('.katex').length,
      width:document.documentElement.scrollWidth,
      sections:document.querySelectorAll('h2').length,
      missing:!!document.body.innerText.match(/EQUATIONBEG|@SEARCH@|@VALUE@|@HASH@/),
      broken:[...document.querySelectorAll('a[href^="#"]')].some(a=>!document.querySelector(a.getAttribute('href')))
    }))
    console.log(width,result)
    if(errors.length||result.missing||result.width>width||result.equations!=math.length||result.sections!=9||result.broken)
      throw Error('Check document layout and links. '+errors.join(' '))
    await page.close()
  }
  const page=await browser.newPage({viewport:{width:657,height:994}})
  await page.emulateMedia({media:'print'})
  await page.goto(pathToFileURL(out).href)
  await page.evaluate(()=>document.fonts.ready)
  await page.evaluate(()=>{
    const contents=document.createElement('div')
    contents.className='contents'
    for(const h of document.querySelectorAll('h2')) {
      const link=document.createElement('a')
      link.href='#'+h.id
      link.textContent=h.textContent
      contents.append(link)
    }
    document.getElementById('s1').before(contents)
    for(const box of document.querySelectorAll('.katex-display')) {
      const row=box.querySelector('.katex')
      const ratio=box.clientWidth/row.scrollWidth
      if(ratio<1) row.style.fontSize=String(Math.floor(parseFloat(getComputedStyle(row).fontSize)*ratio*99)/100)+'px'
      if(row.scrollWidth>box.clientWidth+1) throw Error('An equation exceeds the page width.')
    }
  })
  const line='display:flex;justify-content:space-between;margin:0 18mm;width:100%;color:#33535e;font:9px system-ui;'
  await page.pdf({path:resolve(target,'local-bounds-ru.pdf'),format:'A4',printBackground:true,
    displayHeaderFooter:true,tagged:true,outline:true,
    margin:{top:'17mm',right:'18mm',bottom:'17mm',left:'18mm'},
    headerTemplate:'<div style="'+line+'border-bottom:1px solid #d4dfde;padding-bottom:5px"><b>C11　 /　 КВАДРАТИЧНЫЙ КРИТЕРИЙ</b><span>MIKITA AHARODNI</span></div>',
    footerTemplate:'<div style="'+line+'border-top:1px solid #d4dfde;padding-top:5px"><span>Деполяризующий канал　 ·　 19 декабря 2026</span><span><span class="pageNumber"></span> / <span class="totalPages"></span></span></div>'
  })
} finally { await browser.close() }
