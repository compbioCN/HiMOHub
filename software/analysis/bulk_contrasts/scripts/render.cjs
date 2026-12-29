const {chromium}=require('playwright');
const path=require('path');
const fs=require('fs');
(async()=>{
 const browser=await chromium.launch({headless:true});
 try {
 const page=await browser.newPage({viewport:{width:1260,height:870}});
 await page.goto('file://'+path.resolve('report/bulk_contrasts.html'));
 await page.evaluate(()=>document.fonts.ready);
 await page.emulateMedia({media:'print'});
 const test=async()=>await page.evaluate(()=>Array.from(document.querySelectorAll('section'),s=>Math.round(s.querySelector('footer').getBoundingClientRect().top-s.querySelector('.grid').getBoundingClientRect().bottom)));
 const margins=await test();console.log('bottom clearance',margins)
 await page.pdf({path:'report/bulk_contrasts.pdf',preferCSSPageSize:true,printBackground:true});
 for(let i=0;i<6;i++)await page.locator('section').nth(i).screenshot({path:path.join(process.env.S5,'preview'+i+'.png')});
 for(let i=0;i<5;i++){
 await page.locator('button').nth(i).click();
 if(!await page.locator('.example').nth(i).isVisible())throw Error("example");
 }
 if(Math.min(...margins)<5)throw Error('layout');
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
