const {chromium}=require('playwright')
const path=require('path')
const fs=require('fs')
;(async()=>{
 const browser=await chromium.launch({headless:true})
 try{
 const page=await browser.newPage({viewport:{width:1260,height:870}})
 const issues=[]
 page.on('pageerror',error=>issues.push(error.message))
 await page.goto('file://'+path.resolve('report/program_transfer.html'))
 await page.evaluate(()=>document.fonts.ready)
 await page.emulateMedia({media:'print'})
 const test=async()=>await page.evaluate(()=>Array.from(document.querySelectorAll('section'),s=>Math.round(s.querySelector('footer').getBoundingClientRect().top-s.querySelector('.grid').getBoundingClientRect().bottom)))
 console.log('bottom clearance',await test())
 await page.pdf({path:'report/program_transfer.pdf',preferCSSPageSize:true,printBackground:true})
 const target=fs.mkdtempSync(path.join(require('os').tmpdir(),'program_transfer_sheet_'))
 console.log(target)
 for(let i=0;i<6;i++)await page.locator('section').nth(i).screenshot({path:path.join(target,'panel'+i+'.png')})
 let keys=await page.locator('#sel option').allTextContents()
 let min=999
 for(let k of keys){await page.selectOption('#sel',k);min=Math.min(min,(await test())[5])}
 console.log(keys.length,min)
 for(const g of ['DUOX2','IFIT1','zzznomatch','']){
  await page.fill('#gene',g);console.log(g,await page.locator('#sel option').count(),await page.locator('#view tr').count())
 }
 if(issues.length||keys.length!==53||min<0||(await test()).some(x=>x<0))throw Error('layout or script '+issues.join(' '))
 }finally{await browser.close()}
})()
